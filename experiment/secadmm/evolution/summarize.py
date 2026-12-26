"""Audit the joint-refinement and long SecADMM trajectories, without solver calls.

K includes BE and all BDF2 levels, including an accepted initial guess (K=0).
K_p95 is the nearest-rank quantile. zero_start and zero_end are inclusive,
one-based indices of the first longest stretch, or both zero if there is none.
K_avg_positive excludes K=0; a block having no positive counts gives NaN.
The 100-level block statistics use absolute time-level indices.

The integrated mass drift is the driver's absolute mean drift times the
area. On available snapshots, math.fsum also measures the signed-sum
difference from the original field independently of the parallel reduction.
The energy check uses the change in physical energy for BE and in modified
energy for BDF2, plus dissipation minus signed residual work. Its allowance
is a floating-point check, not a monotonicity theorem. The signed changes
and the actual increases are recorded separately.

total_fft adds algorithm, independent grid checks, and acceptance FFTs.
Normalized runs use the maintained R_h test, including the initial guess.
The accepted grid residual is recorded separately and is not a stopping test.
total_seconds includes assembly, iteration, verification and acceptance.
wall_seconds is the raw invocation time, including I/O. Runs in parallel
should not be used to infer speedups. Paired endpoint L2 distances include
the area of a cell and measure tolerance sensitivity, not discretization error.
"""
import argparse
from contextlib import nullcontext
import csv
import json
import math
from itertools import chain
from pathlib import Path
import struct

import numpy as np


ROOT = Path(__file__).resolve().parents[2] / "results"
SIZES = dict(SS=0.01, NSS1=0.004, NSS2=0.004, PFC=0.125)


def check(value, message):
    if not np.all(value):
        raise ValueError(message)


def close(lhs, rhs, what, atol=1e-14):
    check(np.isclose(lhs, rhs, rtol=3e-12, atol=atol), f"Mismatch in {what}")


def save(path, rows):
    if not rows:
        return
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", newline="", encoding="ascii") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def energy(u, p):
    """Evaluate the physical energy from the stored grid, independent of the FFT."""
    Ku = np.zeros_like(u)
    slope2 = np.zeros_like(u)
    for axis, h in enumerate((p["hx"], p["hy"])):
        forward = (np.roll(u, -1, axis) - u) / h
        backward = np.roll(forward, 1, axis)
        Ku += (backward - forward) / h
        slope2 += (forward**2 + backward**2) / 2
    if p["model"] == "PFC":
        density = (u-Ku)**2 / 2 + u**4 / 4 - p["epsilon"] * u**2 / 2
    else:
        well = (slope2 - 1)**2 / 4 if p["model"] == "SS" else -np.log1p(slope2) / 2
        density = (p["epsilon"] * Ku)**2 / 2 + well
    return np.sum(density) * p["hx"] * p["hy"]


def snapshots(path, p, rows, id_):
    """Read little-endian arrays using the C++ index i*Ny+j. Check every frame."""
    nx, ny = p["nx"], p["ny"]
    dt = p["final_time"] / p["steps"]
    snapshots = []
    with (path / "fields.bin").open("rb") as stream:
        check(stream.read(7) == b"PFFLD01", "Field format")
        check(struct.unpack("<ii", stream.read(8)) == (nx,ny), "Field shape")
        while head := stream.read(12):
            j,t = struct.unpack("<id", head)
            close(t, j * dt, "snapshot time")
            check(0 <= j <= len(rows) and (not snapshots or snapshots[-1]["step"] < j),
                  "Invalid or duplicate snapshot index")
            offset = stream.tell()
            u = np.fromfile(stream, dtype="<f8", count=nx*ny).reshape(nx,ny)
            check(np.isfinite(u), "Nonfinite field")
            E = energy(u, p)
            if j == 0 or j == len(rows):
                name = "initial.bin" if j == 0 else "final.bin"
                check(np.array_equal(np.fromfile(path / name, "<f8"), u.ravel()), name)
            if j:
                close(E, float(rows[j-1]["energy"]), "field energy", 2e-11)
                close(abs(u.mean()-p["actual_initial_mean"]), float(rows[j-1]["mass_error"]),
                      "field mean", 1e-13)
            else:
                close(u.mean(), p["actual_initial_mean"], "initial mean")
                negative_initial = -u.ravel()
            mean = math.fsum(u.ravel())/u.size
            drift = abs(math.fsum(chain(u.ravel(),negative_initial)))/u.size
            snapshots.append(dict(run=id_, step=j, time=t, offset=offset, mean=mean,
                                  fsum_mean_drift=drift, fsum_mass_drift=drift*p["lx"]*p["ly"],
                                  minimum=u.min(), maximum=u.max(), energy=E))
    check(snapshots[0]["step"] == 0 and snapshots[-1]["step"] == len(rows),
          "Missing initial or final frame")
    return snapshots


def iteration_data(path, counts, delta, normalized=False):
    """Validate first crossings, and separate prediction from k=0 acceptance."""
    with (nullcontext() if normalized else (path / "absolute_history.csv").open(newline="")) as a, \
         (path / "iteration_history.csv").open(newline="") as b:
        residuals, parameters = csv.DictReader(a) if a else None, csv.DictReader(b)
        for j, count in enumerate(counts, 1):
            first, layers = math.nan, 0
            for k in range(count+1):
                params = next(parameters)
                row = params if normalized else next(residuals)
                if any((int(item["step"]), int(item["k"])) != (j,k) for item in (row,params)):
                    raise ValueError(f"Nonconsecutive iteration history at step {j}")
                r = float(row["R_h" if normalized else "grid_residual"])
                if not (0 <= r < math.inf and (r <= delta) == (k == count)
                        and (normalized or int(row["accepted"]) == (k == count))):
                    raise ValueError(f"Wrong stopping index at step {j}, k={k}")
                if k == 0:
                    initial = r
                if k == 1:
                    first, layers = r, int(params["predictor_layers"])
            yield initial, first, layers, r
        check((normalized or next(residuals, None) is None) and next(parameters, None) is None,
              "Trailing rows")


def longest_run(counts):
    z = np.asarray(counts) == 0
    start = np.flatnonzero(z & ~np.r_[False,z[:-1]])
    end = np.flatnonzero(z & ~np.r_[z[1:],False])
    if not start.size:
        return 0,0,0
    k = np.argmax(end-start)
    return start[k]+1, end[k]+1, end[k]-start[k]+1


def stats(rows):
    counts = np.array([r["K"] for r in rows])
    nonzero = counts[counts > 0]
    start,end,length = longest_run(counts)
    return dict(K_max=counts.max(), K_avg=counts.mean(), K_median=np.median(counts),
                K_p95=np.quantile(counts,.95,method="inverted_cdf"),
                zero_count=len(rows)-len(nonzero), zero_fraction=np.mean(counts==0),
                K_avg_positive=nonzero.mean() if nonzero.size else math.nan,
                zero_longest=length, zero_start=start, zero_end=end,
                max_grid_residual=max(r["grid_residual"] for r in rows),
                **({"max_"+key:max(r[key] for r in rows)
                    for key in ("R_h","reconstruction_R_h","maintained_residual")}
                   if "R_h" in rows[0] else {}),
                max_mean_drift=max(r["mean_drift"] for r in rows),
                max_mass_drift=max(r["mass_drift"] for r in rows),
                max_certificate=max(r["certificate"] for r in rows),
                max_certificate_excess=max(r["certificate"]-r["bound"] for r in rows),
                max_balance_error=max(abs(r["balance_error"]) for r in rows),
                max_abs_work=max(abs(r["work"]) for r in rows),
                physical_increases=sum(r["delta_physical"] > 0 for r in rows),
                modified_increases=sum(r["step"]>1 and r["delta_scheme"]>0 for r in rows),
                modified_increases_above_bound=sum(r["step"]>1 and r["delta_scheme"]>r["bound"]
                                                    for r in rows),
                max_positive_scheme_change=max(0,max(r["delta_scheme"] for r in rows)),
                **{key:sum(r[key] for r in rows) for key in
                   ("solver_fft","verification_fft","acceptance_fft","total_fft","total_seconds")})


def parse(path, suite, *, normalized=False):
    fields = dict(s.split("=", 1) for s in (path / "results.txt").read_text().splitlines()
                  if "=" in s and s[0] != "=")
    name = path.parent.name
    check(fields["id"] == name and fields["status"] == "complete", "Incomplete run")
    record = json.loads((path.parent/"record.json").read_text())
    check(record["exit"]==0 and record["args"]["role"] == fields["role"], "Bad run record")
    check(fields["mode"] == "evolution" and fields["order"] == "2" and
          fields["startup"] == "backward_euler" and fields["source"] == "none", "Time scheme")
    check(fields["method"] == "SECADMM", "Unexpected solver")
    if normalized:
        # In the original stopping mode C++ writes no absolute_tolerance or
        # stopping_residual line. The reconstructed grid norm is diagnostic.
        check(record["args"]["absolute_tolerance"] == 0 and not record["args"]["grid_normalized"]
              and "absolute_tolerance" not in fields
              and "stopping_residual" not in fields and fields["full_state"] == "false"
              and fields["residual_representation"] == "canonical_fourier_original_gradient",
              "Expected normalized stopping on the maintained Fourier representation")
    else:
        check(fields.get("stopping_residual") == "unscaled_projected_grid_gradient",
              "Unexpected stopping rule")
    tolerance = "tolerance" if normalized else "absolute_tolerance"
    for key in ("nx","ny","steps","threads"):
        fields[key] = int(fields[key])
    for key in ("final_time","beta","epsilon","hx","hy","lx","ly","actual_initial_mean",
                tolerance,"sigma","mobility","invocation_wall_seconds"):
        fields[key] = float(fields[key])
    p = fields
    model = p["model"] if p["model"] != "NSS" else f'NSS{p["beta"]:g}'
    n, count, delta = p["nx"], p["steps"], p[tolerance]
    dt, area = p["final_time"] / count, p["lx"]*p["ly"]
    check(delta == record["args"][tolerance] and 0 < delta < 1,"Unmatched stopping tolerance")
    if suite != "control":
        check(delta == (1e-8 if normalized else 1e-6), "Main trajectory tolerance")
    if suite in ("E13","smooth"):
        close(p["final_time"],(100 if suite=="E13" else count)*SIZES[model],"physical horizon")
        check(n == p["ny"],"Not a square grid")
        cfg = json.loads((Path(__file__).resolve().parents[1]/"cases.json").read_text())
        for key in ("initial","model","lx","ly","epsilon","mean","amplitude","beta"):
            check(record["args"][key]==cfg["smooth"][model][key],f"Mismatch in parameter {key}")
    close(p["sigma"],1/8,"stabilization")
    close(p["mobility"],1,"mobility")
    raw, cost, bal = [read(path/f) for f in ("time_history.csv","e11_steps.csv","balance.csv")]
    check(len(raw) == len(cost) == len(bal) == count, "Missing time levels")
    frames = snapshots(path,p,raw,name)
    counts = [int(r["iterations"]) for r in raw]
    history = list(iteration_data(path,counts,delta,normalized))
    prev_E = frames[0]["energy"]
    prev_modified = math.nan
    rows, running = [],0
    for j,(t,c,b,info,k) in enumerate(zip(raw,cost,bal,history,counts),1):
        initial,first,layers,final = info
        check(all(int(row["step"])==j for row in (t,c,b)) and
              t["accepted"] == c["accepted"] == "1" and int(c["first_below"])==k and
              int(c["second"])==int(j>1) and math.isfinite(float(t["physical_residual"])),
              "Step index, acceptance or time equation residual")
        close(float(t["time"]),dt*j,"physical time")
        grid = float(c["grid_residual"])
        if normalized:
            check(int(t["common_iterations"])==k, f"First normalized crossing at step {j}")
            norm, rebuilt = float(c["maintained_residual"]), float(t["reconstruction_R_h"])
            close(float(t["R_h"]),final,"accepted normalized residual",0.)
            check(0 <= initial <= 1+1e-12 and 0 <= norm < math.inf and 0 <= grid < math.inf
                  and 0 <= rebuilt <= grid*(1+1e-12) and final <= norm*(1+1e-12),
                  f"Residual norms at {j}")
            # Both accepted representations use the same denominator.
            # An initial R_h of one alone does not determine its magnitude.
            close(final*grid,rebuilt*norm,"common normalization",0.)
            if initial < 1-1e-12:
                close(final,norm,"unit normalization",0.)
            diagnostics = dict(initial_R_h=initial, first_R_h=first, R_h=final,
                               reconstruction_R_h=rebuilt, maintained_residual=norm)
        else:
            close(grid,final,"accepted residual",0.)
            diagnostics = dict(initial_grid_residual=initial, first_grid_residual=first)
        E,modified,cert = (float(t[s]) for s in ("energy","modified_energy","certificate"))
        W,D,bound,previous = (float(b[s]) for s in ("work","dissipation","bound","previous"))
        close(previous,prev_E if j==1 else prev_modified,"previous energy",2e-11)
        close(bound,4096*np.finfo(float).eps*(1+abs(E)+abs(modified)+abs(prev_E)),
              "certificate threshold",1e-20)
        change = (E if j==1 else modified)-previous
        error = (change+D-W)-cert
        check(abs(error)<=bound and cert<=bound and D>=-bound, "Residual-work energy balance")
        mean = float(t["mass_error"])
        # PFC checks the mean against the preceding layer, whereas the
        # CSV records absolute drift from the initial mean. Their scales differ.
        check(0 <= mean < math.inf and (model!="PFC" or mean<=j*1e-11),
              f"Mean drift at step {j}")
        running = max(running,k)
        fs,fv,fa = (int(c[h]) for h in ("solver_fft","verification_fft","acceptance_fft"))
        metric_fft = (4 if j==1 else 6) if model=="PFC" else 0
        check(fs == 4*k + 6 + (j==1) and fv == (0 if normalized else 2*(k+1))
              and fa == metric_fft + (4 if normalized else 0), f"FFT counts at step {j}")
        check(fs+fa == int(t["forward_fft"])+int(t["inverse_fft"]) and
              int(c["diagnostic_fft"])==0, "FFT accounting")
        close(float(c["total_seconds"]), float(t["solve_seconds"])+float(c["verification_seconds"]),
              "cost accounting")
        rows.append(dict(step=j,time=dt*j,K=k,K_running_max=running,
                         **diagnostics,predictor_layers=layers,grid_residual=grid,energy=E,
                         modified_energy=modified,delta_physical=E-prev_E,delta_scheme=change,
                         work=W,dissipation=D,certificate=cert,bound=bound,balance_error=error,
                         mean_drift=mean,mass_drift=mean*area,roughness=float(t["W"]),
                         solver_fft=fs,verification_fft=fv,acceptance_fft=fa,total_fft=fs+fv+fa,
                         total_seconds=float(c["total_seconds"])))
        prev_E,prev_modified = E,modified
    summary = dict(run=name,model=model,N=n,Ny=p["ny"],lx=p["lx"],ly=p["ly"],tau=dt,
                   T=p["final_time"],steps=count,delta=delta,threads=p["threads"],
                   K_BE=counts[0],K_max_BDF2=max(counts[1:]),**stats(rows),
                   wall_seconds=p["invocation_wall_seconds"],energy_initial=frames[0]["energy"],
                   energy_final=prev_E,modified_final=prev_modified,variant=p["sec_variant"],
                   initial_mean_driver=p["actual_initial_mean"],initial_mean_fsum=frames[0]["mean"],
                   max_snapshot_mean_drift_fsum=max(s["fsum_mean_drift"] for s in frames),
                   max_snapshot_mass_drift_fsum=max(s["fsum_mass_drift"] for s in frames),
                   last_active=max((i for i,k in enumerate(counts,1) if k),default=0))
    if summary["last_active"]<count and summary["last_active"]>0:
        # The primal guess is the previous accepted array after BE. The
        # extrapolation enters only if an update is actually taken.
        frozen = rows[summary["last_active"]-1:]
        check(all(r["energy"]==frozen[0]["energy"] and r["roughness"]==frozen[0]["roughness"]
                  for r in frozen),"Energy or roughness changed during zero-iteration tail")
        with (path/"fields.bin").open("rb") as stream:
            endpoint = (path/"final.bin").read_bytes()
            for s in frames:
                if s["step"] >= summary["last_active"]:
                    stream.seek(s["offset"])
                    check(stream.read(len(endpoint))==endpoint,"Field changed during zero-iteration tail")
    return summary,rows,frames


def comparison(folder, summaries, out, partial, normalized):
    """Require matched inputs and times for any tighter-tolerance comparison."""
    controls,pairs = [],[]
    files = [*folder.glob("controls*/*/data/results.txt"),*folder.glob("*_tight/data/results.txt")]
    for source in sorted(files):
        y = source.parent
        key = y.parent.name.removesuffix("_tight")
        a = next((s for s in summaries if s["run"]==key),None)
        if not a and partial:
            continue
        if not a:
            raise ValueError(f"Missing matching trajectory for {source}")
        x = folder/key/"data"
        meta = [json.loads((z.parent/"record.json").read_text()) for z in (x,y)]
        tolerance = "tolerance" if normalized else "absolute_tolerance"
        for f in ("model","initial","epsilon","beta","sigma","mobility","lx","ly","nx","ny",
                  "steps","order","final_time","method","mean","amplitude","rho","regularity_safe",
                  "grid_normalized","max_iterations",tolerance):
            va,vb = (item["args"][f] for item in meta)
            check(va>vb>0 if f==tolerance else va==vb, f"Unmatched {f}")
        if normalized:
            check(meta[1]["args"]["absolute_tolerance"]==0,"Mixed stopping criteria")
        check((x/"initial.bin").read_bytes()==(y/"initial.bin").read_bytes(),"Unmatched initial fields")
        name = y.parent.relative_to(folder).as_posix()
        pair = dict(run=a["run"],tighter_run=name,delta=a["delta"],
                    tighter_delta=meta[1]["args"][tolerance],
                    zero_count=a["zero_count"],last_active=a["last_active"],status="complete",
                    failed_step="",reason="",tighter_zero_count="",tighter_last_active="",
                    L2="",Linf="",energy_difference="",tighter_energy_change_in_tail="")
        info = dict(s.split("=",1) for s in source.read_text().splitlines() if "=" in s)
        if info.get("status")=="failed":
            pair.update(status="failure",failed_step=info["failed_step"],reason=info["stop_reason"])
        elif info.get("status")!="complete":
            if partial:
                continue
            raise RuntimeError(f"Pending control {source}")
        else:
            b,rows,frames = parse(y,"control",normalized=normalized)
            b["run"] = name
            controls.append(b)
            save(out/"levels"/(name+".csv"),rows)
            if len(frames)>2:
                save(out/"levels"/(name+"_frames.csv"),frames)
            diff = np.fromfile(x/"final.bin","<f8") - np.fromfile(y/"final.bin","<f8")
            tail = a["last_active"]
            prior = rows[tail-1]["energy"] if tail else b["energy_initial"]
            pair.update(tighter_zero_count=b["zero_count"],tighter_last_active=b["last_active"],
                        L2=np.sqrt(a["lx"]*a["ly"]*np.mean(diff**2)),
                        Linf=np.max(abs(diff)),energy_difference=a["energy_final"]-b["energy_final"],
                        tighter_energy_change_in_tail=b["energy_final"]-prior)
        pairs.append(pair)
    save(out/"control_statistics.csv",controls)
    save(out/"tolerance_pairs.csv",pairs)
    if pairs:
        print(f"Controls: {len(controls)}/{len(pairs)} completed.")


def tables(out, summaries):
    pfc = {(r["N"],r["steps"]):r["K_max"] for r in summaries if r["model"]=="PFC"}
    rows = [dict(N=n, **{f"tau_1_{8*2**k}": pfc.get((n,100*2**k),"--") for k in range(4)})
            for n in (32,64,128,256)]
    save(out/"pfc_max.csv",rows)
    matrix = [r"\begin{tabular}{@{}c|cccc@{}}\hline",
              r"$N$ & $\tau=1/8$ & $1/16$ & $1/32$ & $1/64$ \\ \hline"]
    matrix.extend(" & ".join(map(str,r.values()))+r" \\" for r in rows)
    matrix.extend([r"\hline",r"\end{tabular}"])
    (out/"pfc_max.tex").write_text("\n".join(matrix)+"\n",encoding="ascii")
    for tag in ("mbe","pfc"):
        detail = [r"\begin{tabular}{@{}lrr|rrrr|rrr@{}}\hline",
                  r"Model & $N$ & $\tau$ & $K_{\max}$ & $\bar K$ & $K_{50}$ & $K_{95}$ & $Z$ & $\bar K_+$ & $Z_{\max}$ \\ \hline"]
        last = ""
        for d in summaries:
            m = d["model"]
            if (tag=="pfc") != (m=="PFC"):
                continue
            label = (r"NSS ($\beta="+m[-1]+"$)" if m.startswith("NSS") else m)
            if m!=last and last:
                detail.append(r"\hline")
            tau = f"$1/{round(1/d['tau'])}$" if m=="PFC" else "$"+format(d["tau"],"g")+"$"
            pos = d["K_avg_positive"]
            detail.append(" & ".join(map(str,[label if last!=m else "",d["N"],tau,
                        d["K_max"],f"{d['K_avg']:.2f}",f"{d['K_median']:g}",
                        f"{d['K_p95']:g}",d["zero_count"],f"{pos:.2f}" if np.isfinite(pos)
                        else "--",d["zero_longest"]]))+r" \\")
            last = m
        detail.extend([r"\hline",r"\end{tabular}"])
        (out/f"{tag}_statistics.tex").write_text("\n".join(detail)+"\n",encoding="ascii")


def process(folder, suite, partial, normalized):
    out = folder/("preview" if partial else "analysis")
    summaries,blocks,frames = [],[],[]
    for path in sorted(folder.glob("*/data/results.txt")):
        if path.parent.parent.name.endswith("_tight"):
            continue
        if "status=complete" not in path.read_text():
            if partial:
                continue
            raise RuntimeError(f"Incomplete or failed trajectory {path}")
        try:
            d,rows,snaps = parse(path.parent,suite,normalized=normalized)
        except Exception as err:
            raise ValueError(f"{path}: {err}") from err
        summaries.append(d)
        frames.extend(snaps)
        save(out/"levels"/(d["run"]+".csv"),rows)
        for i in range(0,len(rows),100):
            batch = rows[i:i+100]
            # A zero-iteration acceptance uses no predictor. Evaluate k=1 only
            # when a nonlinear update actually took place.
            suffix = "R_h" if normalized else "grid_residual"
            predicted = [r["first_"+suffix]/r["initial_"+suffix]
                         for r in batch if r["predictor_layers"]>0]
            blocks.append(dict(run=d["run"],step_first=i+1,step_last=i+len(batch),
                               time=batch[-1]["time"],K_running_max=batch[-1]["K_running_max"],
                               predictor_uses=len(predicted),median_first_ratio=np.median(predicted)
                               if predicted else math.nan,energy=batch[-1]["energy"],
                               roughness=batch[-1]["roughness"],**stats(batch)))
    if not summaries:
        raise ValueError(f"No complete trajectory under {folder}")
    summaries.sort(key=lambda r:(list(SIZES).index(r["model"]),r["N"],r["steps"],-r["delta"]))
    if suite=="E13":
        forced = {(m,n,j) for m in SIZES for n in ((32,64,128,256) if m=="PFC" else (64,128,256))
                  for j in ((100,200,400,800) if m=="PFC" else (100,200,400))}
        if not partial:
            check(len(summaries)==len(forced) and
                  {(r["model"],r["N"],r["steps"]) for r in summaries}==forced,
                  "Joint-refinement matrix is incomplete")
        tables(out,summaries)
    else:
        if not partial:
            check({"SS","NSS2","PFC"} <= {r["model"] for r in summaries if r["steps"]>=1000},
                  "Missing long trajectory")
    comparison(folder,summaries,out,partial,normalized)
    save(out/"statistics.csv",summaries)
    save(out/"blocks.csv",blocks)
    save(out/"frames.csv",frames)
    print(f"{suite}: audited {len(summaries)} runs, {sum(r['steps'] for r in summaries)} "
          f"levels and {len(frames)} snapshots. Output: {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path,nargs="?",help="Parent directory of E13 and E15")
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--normalized",action="store_true",default=True,
                      help="Audit the maintained normalized R_h test (default).")
    mode.add_argument("--absolute",dest="normalized",action="store_false",
                      help="Audit legacy absolute grid stopping.")
    parser.add_argument("--suite",choices=["E13","E15","smooth","all"],default="all")
    parser.add_argument("--partial",action="store_true",help="Audit finished runs to preview/ only")
    cli = parser.parse_args()
    if cli.root is None:
        cli.root = ROOT/"normalized" if cli.normalized else ROOT
    for key in (["E13","E15"] if cli.suite=="all" else [cli.suite]):
        if key!="smooth":
            process(cli.root/key,key,cli.partial,cli.normalized)
        smooth = cli.root/"E15"/"smooth"
        if key=="smooth" or (key=="E15" and smooth.exists()):
            process(smooth,"smooth",cli.partial,cli.normalized)
