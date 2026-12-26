"""Check the 128^3 SecADMM bicrystal logs and saved fields without launching a solver.

Use --normalized for E19/normalized (R_h <= 1e-8). The original E19 run
uses the absolute gradient norm <= 1e-6. Both use the maintained spectrum.
"""
import argparse
from itertools import chain
import math
from pathlib import Path
import shutil
import struct

import numpy as np

from run import EXPERIMENT, check, records, table, verify_seeds, recompute

N, L, TAU, EPS = 128, 40*np.pi, 0.5, 0.35
STEPS = (0, 2, 10, 20, 50, 100, 200, 350, 500, 750, 998, 999, 1000)
DISPLAY = (0, 100, 200, 350, 500, 1000)
ROOT = EXPERIMENT/"results/E19"
HEADER, FRAME = 43, 12 + 8*N**3
ABS_TOL, REL_TOL = 1e-6, 1e-8


def settings(folder, complete, normalized=False):
    meta = dict(line.split("=", 1) for line in (folder/"results.txt").read_text().splitlines()
                if "=" in line and not line.startswith("="))
    for key, expected in dict(method="SECADMM", time_scheme="bdf2_cs_stabilized", startup="be_cs",
                              initial_condition="bcc_dual", source="none", boundary="periodic",
                              residual_normalization="max_1_initial_projected_l2").items():
        check(meta[key] == expected, key)
    values = dict(nx=N, ny=N, nz=N, lx=L, ly=L, lz=L, T=500, tau=TAU, mobility=1,
                  mean=-.35, amplitude=1, pfc_epsilon=EPS, stabilization_sigma=.125,
                  opt_atol=0 if normalized else ABS_TOL, opt_rtol=REL_TOL if normalized else 0,
                  mass_tolerance=1e-12, num_threads=8,
                  max_iterations=160, residual_history_time=250,
                  bcc_angle_1=0, bcc_angle_2=np.pi/8,
                  bcc_inner_radius=3*np.pi, bcc_outer_radius=4*np.pi)
    for key, expected in values.items():
        check(float(meta[key]) == expected, key)
    for i in (1, 2):
        check([float(v) for v in meta[f"bcc_center_{i}"].split(",")] == [i*L/3]*3,
              f"Seed {i} center")
    check([float(t) for t in meta["snapshot_times"].split(",")] == [j*TAU for j in STEPS],
          "Unexpected snapshot schedule")
    for axis in "xyz":
        grid = np.loadtxt(folder/f"grid_{axis}.csv", skiprows=1)
        check(grid.shape == (N,) and np.max(np.abs(grid-(np.arange(N)+.5)*L/N)) < 1e-12,
              f"Invalid cell centers on axis {axis}")
    if complete:
        check(meta.get("status") == "complete", "Wait for status=complete")
    return float(meta["actual_initial_mean"])


def check_stopping(r, v, normalized):
    j, k = int(r["step"]), int(r["iterations"])
    norm, r0 = float(r["opt_norm"]), float(v["r0"])
    check(math.isfinite(r0) and r0 >= 0, f"Initial norm at {j}")
    scale = max(1,r0)
    threshold = REL_TOL*scale if normalized else ABS_TOL
    rh = float(r["R_h"])
    check(int(r["accepted"]) == int(v["accepted"]) == int(v["internal_spectrum"]) == 1
          and 0 <= norm == float(v["r_final"]) <= float(v["threshold"])
          == float(r["opt_tolerance"]) == threshold, f"Internal stopping rule at {j}")
    check(math.isclose(rh,norm/scale,rel_tol=1e-13) and (not normalized or rh<=REL_TOL),
          f"Normalized residual at {j}")
    check(0 <= k == int(v["linear_solves"]) <= 160 and
          ((k == 0 and norm == r0) or
           (k > 0 and r0 > threshold and threshold < float(v["r_last_failed"]) < math.inf)),
          f"Initial/last unsuccessful iterate at {j}")
    if k:
        first = float(v["r1"])
        check(math.isfinite(first) and first>=0 and (first<=threshold) == (k==1),
              f"First iteration at {j}")


def diagnostics(folder, last, normalized=False):
    data, stats = records(folder/"diagnostics.csv"), records(folder/"shift_stats.csv")
    if last < STEPS[-1]:  # internal check of a completed prefix during development
        data, stats = data[:last+1], stats[:last]
    check([int(d["step"]) for d in data] == list(range(last+1)), "Incomplete diagnostics")
    check([int(v["step"]) for v in stats] == list(range(1,last+1)), "Incomplete iteration records")
    check(int(data[0]["accepted"]) and float(data[0]["time"]) == 0, "Missing initial state")
    for j, (r,v) in enumerate(zip(data[1:],stats),1):
        k = int(r["iterations"])
        check(all(np.isfinite(float(r[c])) for c in (
            "energy","modified_energy","mass_error","mass_drift","opt_norm","phys_norm",
            "certificate","step_seconds","R_h")), f"Nonfinite diagnostic at {j}")
        check(float(r["time"]) == TAU*j and int(r["startup_step"]) == (j==1)
              and int(r["time_order"]) == min(2,j), f"Time discretization at {j}")
        check_stopping(r,v,normalized)
        degree = min(2,j-1) if k else 0
        check(int(v["prediction_degree"]) == degree and int(v["prox_calls"]) == k-int(degree>0),
              f"Prediction at {j}")
        parts = tuple(int(v[c]) for c in ("fft_linear","fft_residual","fft_verify"))
        # A resumed BDF2 solve may have to transform both history fields.
        check(parts == (2*k,2*k+3,3) and int(r["fft_count"])-sum(parts) in ((1,2) if j>1 else (1,)),
              f"FFT accounting at {j}")
        check(0 <= float(r["mass_error"]) <= 1e-12 and math.isclose(float(r["mass_error"]),
              abs(float(r["mass_drift"]))/L**3,abs_tol=1e-14), f"Mean/mass at {j}")
        # The C++ certificate is the energy difference + dissipation - signed residual work.
        key = "energy" if j==1 else "modified_energy"
        scale = 1+abs(float(r[key]))+abs(float(data[j-1][key]))
        check(float(r["certificate"]) <= 2048*np.finfo(float).eps*scale, f"Energy check at {j}")
    if last>=500:
        inner = records(folder/"inner_history.csv")
        count = int(data[500]["iterations"])
        check([int(z["k"]) for z in inner] == list(range(count+1)), "Iteration trace at t=250")
        scale = max(1,float(stats[499]["r0"]))
        tolerance = REL_TOL if normalized else ABS_TOL/scale
        for i,z in enumerate(inner):
            check(int(z["step"]) == 500 and float(z["time"]) == 250 and
                  math.isclose(float(z["tolerance"]),tolerance,rel_tol=1e-13)
                  and 0 <= float(z["R_h"]) < math.inf
                  and int(z["accepted"]) == (float(z["R_h"]) <= float(z["tolerance"])) == (i==count),
                  f"Inner stopping rule at iteration {i}")
        for z,key in zip(inner, ("r0","r1")):
            check(math.isclose(float(z["R_h"])*scale,float(stats[499][key]),rel_tol=1e-13),
                  f"Midpoint {key}")
        check(float(inner[-1]["R_h"]) == float(data[500]["R_h"]), "Terminal history value")
    return data


def final_check(u, prev, older, data, j, normalized=False):
    """Independently reconstruct the last BDF2 residual, work and energy balance."""
    norm = recompute(u,prev,older,L,TAU)
    reported = float(data[j]["opt_norm"])
    a = (2*N/L*np.sin(np.pi*np.arange(N)/N))**2
    k = a[:,None,None]+a[None,:,None]+a[None,None,:]
    k[0,0,0] = 1
    eta = .125*TAU*EPS**2
    d, old = np.fft.fftn(u-prev), np.fft.fftn(prev-older)
    d[0,0,0] = old[0,0,0] = 0
    parseval = L**3/u.size**2
    correction = 1/(4*TAU*k)+EPS/2
    def modified(hat, step):
        val = float(data[step]["energy"])+parseval*np.sum(correction*abs(hat)**2)
        check(abs(val-float(data[step]["modified_energy"])) < 2e-8, f"Modified energy at {step}")
        return float(val)
    change = modified(d,j)-modified(old,j-1)
    diss = parseval*np.sum((1/(TAU*k)+eta*k-EPS/2)*abs(d)**2+correction*abs(d-old)**2)
    r = (1.5*d-.5*old)/(TAU*k)+(1-k)**2*np.fft.fftn(u)+eta*k*d
    r += np.fft.fftn(u**3-EPS*(2*prev-older))
    r[0,0,0] = 0
    work = parseval*np.vdot(d,r).real
    cert = change+diss-work
    check(abs(cert-float(data[j]["certificate"])) < 3e-8, "Final residual work check")
    check(abs(norm-reported)<1e-9 and abs(np.sqrt(parseval*np.sum(abs(r)**2))-norm)<1e-9,
          f"Final residual mismatch, grid {norm}, internal {reported}")
    threshold = float(data[j]["opt_tolerance"])
    result = dict(final_internal=reported,final_grid=norm)
    if normalized:
        # Recomputing the rounded array is diagnostic only. The solver uses
        # the maintained spectrum with its initial scale frozen for this step.
        result.update(final_R_h=float(data[j]["R_h"]), final_abs_threshold=threshold,
                      final_grid_meets_scaled_threshold=int(norm<=threshold))
    else:
        result.update(final_grid_meets_atol=int(norm<=ABS_TOL))
    return dict(**result,final_modified_change=change,final_dissipation=diss,
                final_residual_work=work,final_numpy_certificate=cert)


def audit(folder, last=1000, normalized=False):
    complete = last==STEPS[-1]
    mean = settings(folder,complete,normalized)
    data = diagnostics(folder,last,normalized)
    frames, tail = [], []
    with (folder/"fields.bin").open("rb") as f:
        check(f.read(7)==b"PFC3FD1" and struct.unpack("<3i3d",f.read(36))==(N,N,N,L,L,L),
              "Field header")
        for j in STEPS:
            if j>last:
                break
            check(f.read(12)==struct.pack("<id",j,TAU*j), f"Expected frame {j}, t={TAU*j}")
            u = np.fromfile(f,"<f8",N**3).reshape((N,N,N))
            if j==0:
                seed = verify_seeds(u,L)
                check(seed<1e-12, "Seed locations, orientations, or axis order")
                negative_initial = -u
            # Sum both fields together to avoid rounding their means before subtraction.
            drift = math.fsum(chain(u.flat, negative_initial.flat))/u.size
            check(abs(drift) <= 1e-12, f"Independent mean drift on frame {j}")
            check(abs(u.mean()-mean)<1e-12,f"Mean drift on frame {j}")
            ku = sum(2*u-np.roll(u,1,axis)-np.roll(u,-1,axis) for axis in range(3))*(N/L)**2
            energy = L**3*np.mean(.5*(u-ku)**2+.25*u**4-.5*EPS*u**2)
            check(abs(energy-float(data[j]["energy"]))<2e-8,f"Physical energy at {j}")
            frames.append(dict(step=j,time=TAU*j,energy=energy,mean=u.mean(),
                               rms_density_contrast=np.std(u),
                               rms_density_gradient=np.sqrt(np.mean(u*ku)),
                               mean_drift_fsum=drift,u_min=u.min(),
                               u_max=u.max(),fraction_u_positive=np.mean(u>0)))
            if j>=998:
                tail.append(u)
        if complete:
            check(not f.read(1),"Unexpected extra snapshots")
    def stats(start,end):
        part=data[start:end+1]
        count=[int(r["iterations"]) for r in part]
        def values(col):
            return np.array([float(r[col]) for r in part])
        result = dict(first_step=start,last_step=end,iterations=sum(count),k_min=min(count),
                    k_max=max(count),k_mean=np.mean(count),k_zero=count.count(0),
                    fft=sum(int(r["fft_count"]) for r in part),
                    max_abs_residual=max(values("opt_norm")),max_mean_error=max(values("mass_error")),
                    max_abs_mass_drift=max(abs(values("mass_drift"))),
                    max_certificate=max(values("certificate")),seconds=sum(values("step_seconds")))
        if normalized:
            result.update(max_R_h=max(values("R_h")), min_abs_threshold=min(values("opt_tolerance")),
                          max_abs_threshold=max(values("opt_tolerance")))
        return result
    blocks = [stats(j,min(j+99,last)) for j in range(1,last+1,100)]
    # The BE inequality concerns physical energy; compare modified energies from j=1.
    change = np.diff([float(r["modified_energy"]) for r in data[1:]])
    physical = np.diff([float(r["energy"]) for r in data])
    summary = dict(steps=last,tau=TAU,T=TAU*last,mean=mean,seed_linf=seed,
                   max_frame_mean_drift_fsum=max(abs(f["mean_drift_fsum"]) for f in frames),
                   max_bdf2_energy_change=max(change),modified_increases=int(np.sum(change>0)),
                   max_physical_change=max(physical),physical_increases=int(np.sum(physical>0)),
                   energy_start=frames[0]["energy"],energy_end=float(data[last]["energy"]),
                   **stats(1,last))
    if complete:
        summary.update(final_check(*tail[::-1],data,last,normalized))
    return summary,frames,blocks


def compare_early(folder, short_run):
    """Compare the two independent trajectories only where their records overlap."""
    a, b = [records(p/"diagnostics.csv") for p in (folder, short_run)]
    check(len(b) == 101 and len(a) >= len(b), "Expected the 100-step comparison")
    differences = sum(x["iterations"] != y["iterations"] for x,y in zip(a[1:], b[1:]))
    largest = 0.
    with (folder/"fields.bin").open("rb") as f, (short_run/"fields.bin").open("rb") as g:
        check(f.read(HEADER) == g.read(HEADER), "Different grids")
        for j in STEPS[:6]:
            check(f.read(12) == g.read(12) == struct.pack("<id",j,j*TAU), f"Early frame {j}")
            x, y = (np.fromfile(stream, "<f8", N**3) for stream in (f,g))
            check(x.size == y.size == N**3 and np.isfinite(y).all(), f"Early array {j}")
            largest = max(largest, float(np.max(np.abs(x-y))))
        check(not g.read(1), "Unexpected early frames")
    return dict(early_count_differences=differences,early_max_grid_difference=largest)


def compact(folder, dest):
    """Copy selected bytes without reordering or interpolating any grid value."""
    dest.mkdir(parents=True,exist_ok=False)
    with (folder/"fields.bin").open("rb") as src,(dest/"fields.bin").open("xb") as out:
        out.write(src.read(HEADER))
        for j in DISPLAY:
            src.seek(HEADER+STEPS.index(j)*FRAME)
            payload=src.read(FRAME)
            check(len(payload)==FRAME and payload[:12]==struct.pack("<id",j,j*TAU),f"Frame {j}")
            out.write(payload)
    for name in ("fields_format.txt","grid_x.csv","grid_y.csv","grid_z.csv"):
        shutil.copyfile(folder/name,dest/name)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--normalized",action="store_true",
                     help="Require opt_atol=0 and opt_rtol=1e-8. Use E19/normalized by default.")
    cli.add_argument("--source",type=Path)
    cli.add_argument("--reference",type=Path,help="Compare against the separate 100-step trajectory")
    cli.add_argument("--out",type=Path)
    cli.add_argument("--compact",type=Path,nargs="?",const=True,
                     help="New directory for t=0,50,100,175,250,500")
    args=cli.parse_args()
    base=ROOT/"normalized" if args.normalized else ROOT
    args.source=args.source or base/"bcc"
    args.out=args.out or base/"analysis"
    if args.compact is True:
        args.compact=base/"display"
    for dest in (args.out,args.compact):
        if dest is not None:
            check(not dest.resolve().is_relative_to(args.source.resolve()),"Use a separate destination")
    summary,frames,blocks=audit(args.source,normalized=args.normalized)
    if args.reference is not None:
        summary.update(compare_early(args.source, args.reference))
    args.out.mkdir(parents=True,exist_ok=True)
    for name,rows in (("summary",[summary]),("frames",frames),("blocks",blocks)):
        table(args.out/(name+".csv"),rows)
    if args.compact:
        compact(args.source,args.compact)
    for key,val in summary.items():
        print(key,val)
