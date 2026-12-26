"""E16: independent 3D PFC growth, frozen-problem timings, and NumPy checks."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
from statistics import median
import struct
import subprocess
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
EXPERIMENT = ROOT / "experiment"
SOLVERS = ("ADMM", "SecADMM", "PSD")
GRIDS = (32, 64, 128)
SUFFIX = ".exe" if os.name == "nt" else ""
COLS = ("N threads method iterations fft seconds peak_bytes residual threshold "
        "mean_error energy certificate accepted initial_norm denominator R_h").split()
BE_TOL, BDF2_TOL = 1e-10, 1e-8


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def records(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def table(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def run_frozen(args):
    exe = args.build / ("pfc_frozen" + SUFFIX)
    out = args.out / "frozen"
    out.mkdir(exist_ok=False, parents=True)
    flags = args.build / "CMakeFiles/pfc_frozen.dir/flags.make"
    meta = dict(platform=platform.platform(), cpu=platform.processor(),
                logical_cores=os.cpu_count(), threads=args.threads, OMP_DYNAMIC=False,
                executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                fft="PFC/code/3d_order2/include/FFTSolver.h, radix two",
                repetitions=3, warmups_per_method=1,
                stopping="R_h = ||r_k||_h / max(1, ||r_0||_h)",
                be_tolerance=BE_TOL, bdf2_tolerance=BDF2_TOL,
                be_residual="maintained spectrum", bdf2_residual="physical array")
    if flags.is_file():
        meta["compiler"] = [s for s in flags.read_text().splitlines()
                            if s.startswith(("# compile", "CXX_FLAGS"))]
    (out/"protocol.json").write_text(json.dumps(meta, indent=2))
    methods = list(SOLVERS)
    raw = []
    for n in GRIDS:
        folder = out / f"N{n}"
        folder.mkdir()
        jobs = [(0, "BE", "BE")] + [(0, m, "check" + m) for m in methods]
        for rep in range(1, 4):
            jobs.extend((rep, m, f"{rep:02d}{m}") for m in methods)
            methods = methods[1:] + methods[:1]
        for rep, m, name in jobs:
            cmd = [str(exe), str(n), str(args.threads), m, str(folder), name]
            result = subprocess.run(cmd, env=dict(os.environ, OMP_DYNAMIC="FALSE",
                                                   OMP_NUM_THREADS=str(args.threads)),
                                    text=True, capture_output=True)
            if result.stderr:
                (folder / (name+".log")).write_text(result.stderr)
            if not result.stdout.strip():
                result.check_returncode()
            row = dict(zip(COLS, result.stdout.strip().split(","), strict=True))
            row.update(run_id=name, repeat=rep)
            raw.append(row)
            table(out / "runs.csv", raw)
            print(n, name, row["iterations"], row["seconds"], flush=True)
            result.check_returncode()
        fingerprints = {f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                        for f in folder.glob("*.bin")}
        (folder/"sha256.json").write_text(json.dumps(fingerprints, indent=2))
    audit_frozen(args.out)


def run_growth(args):
    folder = args.out / "bcc"
    check(not folder.exists(), "Growth directory already exists")
    cmd = [str(args.build / "pfc" / ("pfc3d_order2"+SUFFIX)),
           "--config", str(EXPERIMENT/"configs/pfc_growth/3d.cfg"),
           "--method", "SECADMM", "--num_threads", "4", "--T", "50",
           "--snapshot_times", "0,1,5,10,25,50", "--residual_history_time", "25",
           "--opt_atol", "1e-6", "--opt_rtol", "0", "--max_iterations", "160",
           "--output", str(folder)]
    # Successful completion removes restart files. Retain two accepted
    # histories for an independent off-line check of the physical arrays.
    checkpoints = [50, 75]
    with subprocess.Popen(cmd) as process:
        while process.poll() is None:
            time.sleep(0.25)
            if checkpoints and (folder/"diagnostics.csv").is_file():
                data = records(folder/"diagnostics.csv")
                if data and int(data[-1]["step"]) > checkpoints[0]:
                    j = checkpoints.pop(0)
                    shutil.copyfile(folder/"checkpoint.bin", folder/f"audit_{j}.bin")
        check(process.returncode == 0, "Crystal growth did not complete")
    audit_growth(args.out)


def recompute(u, u1, u0, length, tau):
    n = len(u)
    a = (2*n/length * np.sin(np.pi*np.arange(n)/n))**2
    k = a[:, None, None] + a[None, :, None] + a[None, None, :]
    k[0, 0, 0] = 1
    eta = 0.125 * tau * 0.35**2
    r = np.fft.fftn(1.5*u - 2*u1 + 0.5*u0) / (tau*k)
    r += (1-k)**2 * np.fft.fftn(u)
    r += eta*k * np.fft.fftn(u-u1)
    r += np.fft.fftn(u**3 - 0.35*(2*u1-u0))
    r[0, 0, 0] = 0
    return float(np.sqrt(np.sum(np.abs(r)**2)*length**3) / u.size)


def verify_seeds(u, L):
    """Reconstruct both compactly supported BCC profiles in local coordinates."""
    x = (np.arange(len(u)) + 0.5)*(L/len(u))
    ref = np.full_like(u, -0.35)
    for center, theta in ((L/3, 0.), (2*L/3, np.pi/8)):
        # Each ball lies strictly inside the cell. Points outside its small
        # enclosing cube are identically liquid before adding the other seed.
        index = np.flatnonzero(np.abs(x-center) < 4*np.pi)
        d = x[index] - center
        dx, dy, dz = np.meshgrid(d,d,d,indexing="ij")
        radius = np.sqrt(dx*dx+dy*dy+dz*dz)
        s = np.clip(radius/np.pi-3, 0., 1.)
        weight = 1 - s**3*(10-15*s+6*s*s)
        a = np.cos((np.cos(theta)*dx + np.sin(theta)*dy)/np.sqrt(2))
        b = np.cos((np.cos(theta)*dy - np.sin(theta)*dx)/np.sqrt(2))
        c = np.cos(dz/np.sqrt(2))
        ref[np.ix_(index,index,index)] += weight*(a*b+a*c+b*c)
    return float(np.max(np.abs(ref-u)))


def audit_trace(path, row, initial, tolerance):
    series = records(path / (row["run_id"]+".csv"))
    k = int(row["iterations"])
    scale = max(1., initial)
    check([int(s["iteration"]) for s in series] == list(range(k+1)), row)
    check(float(row["initial_norm"]) == initial and float(row["denominator"]) == scale, row)
    check(math.isclose(float(series[0]["residual"]), initial, rel_tol=1e-12, abs_tol=1e-12), row)
    check(math.isclose(float(row["threshold"]), tolerance * scale, rel_tol=1e-14), row)
    for s in series:
        norm = float(s["residual"])
        check(0 <= norm < math.inf and math.isclose(float(s["R_h"]), norm/scale, rel_tol=1e-14), s)
    check(all(float(s["R_h"]) > tolerance for s in series[:-1]), row)
    check(float(series[-1]["R_h"]) == float(row["R_h"]) <= tolerance, row)
    check(float(series[-1]["residual"]) == float(row["residual"]), row)
    check(int(row["accepted"]) == 1 and abs(float(row["mean_error"])) <= 1e-12, row)
    check(int(series[-1]["fft"]) == int(row["fft"]), row)


def audit_frozen(out):
    folder = out/"frozen"
    protocol = json.loads((folder/"protocol.json").read_text())
    check(protocol.get("be_tolerance") == BE_TOL and protocol.get("bdf2_tolerance") == BDF2_TOL,
          "Expected normalized E16 data in a separate directory")
    raw = records(folder/"runs.csv")
    check(len(raw) == len(GRIDS)*(1+4*len(SOLVERS)), "Incomplete 3D benchmark")
    check({int(r["threads"]) for r in raw} == {protocol["threads"]}, "Mixed thread counts")
    summary = []
    for n in GRIDS:
        path = folder/f"N{n}"
        runs_n = [r for r in raw if int(r["N"]) == n]
        check([r["method"] for r in runs_n[:4]] == ["BE", *SOLVERS], "Missing warmup")
        for i in range(3):
            expected = SOLVERS[i:]+SOLVERS[:i]
            check(tuple(r["method"] for r in runs_n[4+i*3:7+i*3]) == expected,
                  f"Invalid run order at N={n}")
        for name, digest in json.loads((path/"sha256.json").read_text()).items():
            check(hashlib.sha256((path/name).read_bytes()).hexdigest() == digest, name)
        def load(name):
            return np.fromfile(path/(name+".bin"), "<f8").reshape(n, n, n)
        u0, u1 = load("u0"), load("u1")
        a = np.cos((np.arange(n)+0.5)*(2*np.pi/n))
        ref = -0.35+0.1*a[:,None,None]*a[None,:,None]*a[None,None,:]
        check(np.max(np.abs(u0-ref)) < 1e-14, "Initial grid")
        audit_trace(path, runs_n[0], float(runs_n[0]["initial_norm"]), BE_TOL)
        initial = float((path/"initial_norm.txt").read_text())
        denominator = max(1., initial)
        check(math.isclose(initial, recompute(u1,u1,u0,2*np.pi,.125), abs_tol=1e-8),
              "Initial residual disagrees with the independently read field")
        for row in runs_n[1:]:
            audit_trace(path, row, initial, BDF2_TOL)
            check(int(row["fft"]) == 4*int(row["iterations"])+7, row)
        for m in SOLVERS:
            runs = [r for r in raw if int(r["N"]) == n and r["method"] == m and int(r["repeat"])]
            check([int(r["repeat"]) for r in runs] == [1, 2, 3], (n,m))
            k = int(runs[0]["iterations"])
            check(all(int(row["iterations"]) == k for row in runs), "Iteration count changed")
            u = load(m)
            independent = recompute(u, u1, u0, 2*np.pi, 0.125)
            # Independent transforms have their own rounding error. Keep
            # both norms and audit the stopping event in the solver trace.
            check(abs(independent-float(runs[0]["residual"])) < 1e-8,
                  (n, m, independent))
            times = [float(r["seconds"]) for r in runs]
            memory = [int(r["peak_bytes"])/2**20 for r in runs]
            summary.append(dict(N=n, M=n**3, threads=runs[0]["threads"], method=m,
                                iterations=k, fft=4*k+7, seconds=median(times),
                                seconds_min=min(times), seconds_max=max(times),
                                peak_MiB=median(memory), peak_min_MiB=min(memory),
                                peak_max_MiB=max(memory),
                                max_residual=max(float(r["residual"]) for r in runs),
                                first_numpy_residual=independent,
                                initial_norm=initial, denominator=denominator,
                                max_R_h=max(float(r["R_h"]) for r in runs),
                                first_numpy_R_h=independent/denominator,
                                ns_per_K_M_log2M=1e9*median(times)/(k*n**3*math.log2(n**3)) if k else ""))
    table(folder/"summary.csv", summary)
    with (folder/"compact.tex").open("w", encoding="ascii") as f:
        print(r"\begin{tabular}{rlrrrrr}\hline", file=f)
        print(r"$N$ & Method & $K$ & FFTs & Time (s) & Peak (MiB) & $R_h$ \\\hline", file=f)
        for i, row in enumerate(summary):
            n = str(row["N"]) if i%3 == 0 else ""
            mantissa, exponent = format(row["max_R_h"], ".2e").split("e")
            r = "$" + mantissa + r"\times 10^{" + str(int(exponent))+"}$"
            print(n, "&", row["method"], "&", row["iterations"], "&", row["fft"],
                  "&", format(row["seconds"], ".4f"), "&", format(row["peak_MiB"], ".1f"),
                  "&", r, r"\\", file=f)
            if i%3 == 2:
                print(r"\hline", file=f)
        print(r"\end{tabular}", file=f)


def audit_growth(out):
    folder = out/"bcc"
    data = records(folder/"diagnostics.csv")
    check([int(r["step"]) for r in data] == list(range(101)), "Incomplete trajectory")
    check(all(int(r["accepted"]) for r in data), "Acceptance")
    frames = []
    with (folder/"fields.bin").open("rb") as f:
        check(f.read(7) == b"PFC3FD1", "Field magic")
        nx, ny, nz, L, ly, lz = struct.unpack("<3i3d", f.read(36))
        check(nx == ny == nz == 128 and L == ly == lz, "Grid")
        for step in (0,2,10,20,50,100):
            j, t = struct.unpack("<id", f.read(12))
            check(j == step and t == j/2, "Snapshot time")
            u = np.fromfile(f, "<f8", nx**3).reshape(nx,ny,nz)
            if not j:
                avg = u.mean()
                seed_linf = verify_seeds(u, L)
                check(seed_linf < 1e-12, "Incorrect BCC seed locations or orientations")
            check(abs(u.mean()-avg) < 1e-12, "Frame mean drift")
            ku = sum(2*u-np.roll(u,1,a)-np.roll(u,-1,a) for a in range(3))*(nx/L)**2
            energy = (0.5*(u-ku)**2+0.25*u**4-0.175*u*u).mean()*L**3
            check(abs(energy-float(data[j]["energy"])) < 1e-8, "Frame energy")
            frames.append(dict(step=j, time=t, energy=energy, mean=u.mean(),
                               u_min=u.min(), u_max=u.max(), fraction_u_positive=(u>0).mean()))
        check(not f.read(1), "Extra snapshots")
    table(folder/"frames.csv", frames)
    audits=[]
    for j in (50,75):
        with (folder/f"audit_{j}.bin").open("rb") as f:
            check(f.read(7) == b"PFC3BD2", "Checkpoint magic")
            f.seek(struct.unpack("<Q", f.read(8))[0], 1)
            check(struct.unpack("<i", f.read(4))[0] == j, "Checkpoint time")
            f.seek(4*8+8+4,1)
            def read():
                return np.fromfile(f,"<f8",nx**3).reshape(nx,ny,nz)
            u, u1 = read(), read()
            check(f.read(1) == b"\0", "Unexpected warm multiplier")
            u0 = read()
            check(not f.read(1), "Extra checkpoint data")
        physical = recompute(u,u1,u0,L,0.5)
        r = float(data[j]["opt_norm"])
        check(physical <= 1e-6 and abs(physical-r) < 1e-9, (j, r, physical))
        audits.append(dict(step=j, internal=r, numpy_grid=physical))
    table(folder/"audit.csv",audits)
    steps = data[1:]
    count = [int(r["iterations"]) for r in steps]
    check(all(float(r["opt_norm"]) <= 1e-6 for r in steps), "Absolute threshold")
    table(folder/"summary.csv",[dict(steps=100,tau=0.5,T=50,mean=avg,seed_linf=seed_linf,
          iterations=sum(count),k_max=max(count),k_mean=np.mean(count),
          k_zero=count.count(0),fft=sum(int(r["fft_count"]) for r in steps),
          max_abs_residual=max(float(r["opt_norm"]) for r in steps),
          max_mean_error=max(float(r["mass_error"]) for r in steps),
          max_abs_mass_drift=max(abs(float(r["mass_drift"])) for r in steps),
          max_certificate=max(float(r["certificate"]) for r in steps),
          max_bdf2_energy_change=max(np.diff([float(r["modified_energy"]) for r in steps])),
          concurrent_wall_seconds=sum(float(r["step_seconds"]) for r in steps))])


def combine(out):
    """Combine verified single-step measurements; never start a solver."""
    models = ("SS", "NSS2", "PFC")
    keys = [(m, n, s) for m in models for n in GRIDS for s in SOLVERS]
    rows = records(out/"mbe/summary.csv")
    rows += [dict(model="PFC", **v) for v in records(out/"frozen/summary.csv")]
    by_key = {(v["model"], int(v["N"]), v["method"]): v for v in rows}
    check(len(rows) == len(keys) and set(by_key) == set(keys), "Expected 27 single-step problems")
    check(len({v["threads"] for v in rows}) == 1, "Inconsistent thread counts")
    for v in rows:
        scale = max(1., float(v["initial_norm"]))
        check(scale == float(v["denominator"]), "Incorrect normalization")
        check(0 <= float(v["max_R_h"]) <= BDF2_TOL, "Normalized residual")
        for raw, normalized in (("max_residual", "max_R_h"), ("first_numpy_residual", "first_numpy_R_h")):
            check(math.isclose(float(v[raw])/scale, float(v[normalized]), rel_tol=1e-14), v)
    common = ("model N M threads method iterations fft seconds seconds_min seconds_max "
              "peak_MiB max_residual first_numpy_residual initial_norm denominator "
              "max_R_h first_numpy_R_h ns_per_K_M_log2M").split()
    table(out/"combined.csv", [{c: by_key[k][c] for c in common} for k in keys])
    with (out/"combined.tex").open("w") as f:
        print(r"\begin{tabular}{lr|rrr|rrr}\hline", file=f)
        print(r" & & \multicolumn{3}{c|}{Iterations} & \multicolumn{3}{c}{Median time (s)} \\", file=f)
        print(r"Model & $N$ & ADMM & SecADMM & PSD & ADMM & SecADMM & PSD \\\hline", file=f)
        for m in models:
            for n in GRIDS:
                group = [by_key[m,n,s] for s in SOLVERS]
                name = r"NSS ($\beta=2$)" if m == "NSS2" else m
                cols = [name if n == GRIDS[0] else "", str(n)]
                cols += [v["iterations"] for v in group]
                cols += [format(float(v["seconds"]), ".4f") for v in group]
                print(" & ".join(cols) + r"\\", file=f)
            print(r"\hline", file=f)
        print(r"\end{tabular}", file=f)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("growth","frozen","check","check-growth","check-frozen","combine"))
    cli.add_argument("--threads", type=int, default=8)
    cli.add_argument("--build", type=Path, default=EXPERIMENT/"build/extension3d")
    cli.add_argument("--out", type=Path,
                     help="E16 root, default results/normalized/E16 or results/E16 for archived growth")
    a = cli.parse_args()
    if a.out is None:
        a.out = EXPERIMENT / ("results/E16" if a.mode in ("growth", "check-growth")
                              else "results/normalized/E16")
    if a.mode == "growth":
        run_growth(a)
    elif a.mode == "frozen":
        run_frozen(a)
    elif a.mode == "combine":
        combine(a.out)
    else:
        if a.mode == "check-growth" or (a.mode == "check" and (a.out/"bcc").is_dir()):
            audit_growth(a.out)
        if a.mode != "check-growth":
            audit_frozen(a.out)
