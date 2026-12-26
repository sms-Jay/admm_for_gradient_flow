"""Rebuild the first-BDF2 mesh table from archived iteration histories or a fresh run."""
import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import json
from math import exp, isfinite, log
import os
from pathlib import Path
import shutil
from statistics import median
import subprocess

HERE = Path(__file__).resolve().parent
GRIDS = (32, 64, 128, 256, 512)
LABELS = {"SS": "SS", "NSS1": r"NSS ($\beta=1$)", "NSS2": r"NSS ($\beta=2$)", "PFC": "PFC"}
DEFAULT = HERE.parents[1] / "results" / "normalized" / "mesh"
BE_FILES = ("results.txt","replay.bin","initial.bin","final.bin","time_history.csv","iteration_history.csv")
REPEATS = {"ADMM": 1, "SecADMM": 1}
LEGACY_REPEATS = {"ADMM": 3, "SecADMM": 5, "PSD": 3}
BE_TOL = 1e-10
TOL = 1e-8
LEGACY_TOL = 1e-6


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def key(row):
    return (row["model"], int(row["N"]), row.get("phase", "BDF2"),
            row.get("method", "ADMM"), int(row.get("repeat", 1)))


def archive(folder):
    runs, histories = {}, defaultdict(list)
    for row in read(folder / "runs.csv.gz"):
        check(key(row) not in runs, f"Duplicate {key(row)}")
        runs[key(row)] = row
    for row in read(folder / "be.csv.gz"):
        histories[key(dict(row, phase="BE"))].append(row)
    for row in read(folder / "bdf2.csv.gz"):
        histories[key(row)].append(row)
    return runs, histories


def save_archive(out, runs, histories):
    """Keep original CSV precision, normalized stopping data and shared-history digests."""
    def export(name, fields, data):
        with gzip.open(out / (name+".csv.gz"), "xt", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fields, extrasaction="ignore")
            writer.writeheader()
            for ident, row in data:
                model,n,phase,method,rep = ident
                writer.writerow(dict(row, model=model, N=n, phase=phase, method=method, repeat=rep,
                                     tolerance=BE_TOL if phase=="BE" else TOL))
    common = ["model","N","phase","method","repeat","tolerance"]
    export("runs", common + ["iterations","R_h","accepted","stop_reason","history_sha256",
                             "initial_sha256","final_sha256"], runs.items())
    for phase in ("BE","BDF2"):
        export(phase.lower(), common + ["step","k","R_h","forward_fft","inverse_fft"],
               ((key,row) for key,series in histories.items() if key[2]==phase for row in series))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def be_source(root, models, grids, cases):
    """Accept prior BE histories only when both configuration and field digests match."""
    if not root.is_dir() or not (HERE/"runs.csv.gz").is_file():
        return {}
    records = {key(r):r for r in read(HERE/"runs.csv.gz") if r["phase"]=="BE"}
    sources = {}
    for model in models:
        for n in grids:
            old = root/f"E11_A_history_{model}_{n}x{n}_o2_ADMM_base"/"r1"/"attempt_1"
            if not all((old/file).is_file() for file in BE_FILES):
                continue
            record = records[model,n,"BE","ADMM",1]
            cfg = dict(line.split("=",1) for line in (old/"results.txt").read_text().splitlines()
                       if "=" in line and not line.startswith("="))
            check(cfg["method"]=="ADMM" and cfg["mode"]=="evolution" and cfg["cold"]=="true"
                  and cfg["startup"]=="backward_euler" and cfg["full_state"]=="false"
                  and cfg["residual_representation"]=="canonical_fourier_original_gradient"
                  and cfg["status"]=="complete" and "absolute_tolerance" not in cfg
                  and float(cfg["tolerance"])==BE_TOL, f"Incompatible BE test: {old}")
            expected = dict(cases[model], nx=n, ny=n)
            for field in ("model","initial","source","nx","ny","order","steps","lx","ly","rho",
                          "final_time","epsilon","mean","amplitude","beta","sigma","mobility"):
                val = expected[field]
                actual = cfg[field] if isinstance(val,str) else float(cfg[field])
                check(actual == val, f"Incompatible BE parameter {field}: {old}")
            for file, name in (("initial","initial"),("final","final"),("replay","history")):
                check(digest(old/(file+".bin"))==record[name+"_sha256"],f"Incompatible BE field: {old}")
            sources[model,n] = old
    return sources


def recompute(exe, out, models, grids, repeats, threads, fresh_be):
    """Use one common normalized BE replay for each pair of BDF2 solves."""
    raw = out / "raw"
    cases = json.loads((HERE.parent / "cases.json").read_text(encoding="utf-8"))["smooth"]
    imports = {} if fresh_be else be_source(HERE.parents[1]/"results/E11/formal/runs",models,grids,cases)
    raw.mkdir()  # Refuse to overwrite even an incomplete previous experiment.
    runs, histories = {}, {}
    for model in models:
        for n in grids:
            base = dict(cases[model], nx=n, ny=n, threads=threads, study="E12")
            tau = base["final_time"]
            replay = raw / f"{model}_{n}_BE_ADMM_1" / "replay.bin"
            jobs = [("BE", "ADMM", 1)] + [
                ("BDF2", method, i) for method, count in repeats.items() for i in range(1, count+1)]
            for phase, method, i in jobs:
                be = phase == "BE"
                name = f"{model}_{n}_{phase}_{method}_{i}"
                dest = raw / name
                args = dict(base, id=name, method=method.upper(), output=dest,
                            role="A_history" if be else "A_formal")
                if be:
                    args.update(absolute_tolerance=0, tolerance=BE_TOL, mode="evolution",
                                start_time=0, history_step=1, replay_times=tau)
                else:
                    args.update(absolute_tolerance=0, tolerance=TOL, grid_normalized=False,
                                mode="window", start_time=tau, history_step=2, replay=replay)
                cmd = [str(exe.resolve())]
                for option, value in args.items():
                    cmd.extend(["--"+option, str(value).lower() if isinstance(value, bool) else str(value)])
                if be and (model,n) in imports:
                    old = imports[model,n]
                    print(name,"reused",flush=True)
                    dest.mkdir()
                    for f in BE_FILES:
                        shutil.copyfile(old/f,dest/f)
                    (raw/(name+".json")).write_text(json.dumps({"source":str(old)}), encoding="utf-8")
                else:
                    print(name, flush=True)
                    (raw / (name+".json")).write_text(json.dumps(cmd, indent=2), encoding="utf-8")
                    with (raw / (name+".log")).open("wb") as log:
                        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True,
                                       env=dict(os.environ, OMP_DYNAMIC="FALSE", OMP_NUM_THREADS=str(threads)))
                k = model, n, phase, method, i
                time_row, = read(dest / "time_history.csv")
                runs[k] = dict(time_row, tolerance=args["tolerance"], history_sha256=digest(replay),
                               initial_sha256=digest(dest / "initial.bin"),
                               final_sha256=digest(dest / "final.bin"))
                histories[k] = read(dest / "iteration_history.csv")
    return runs, histories


def verify(runs, histories, models, grids, repeats, legacy=False):
    """Find the first passing index from raw data, including the initial guess."""
    expected = {(m, n, "BE", "ADMM", 1) for m in models for n in grids}
    expected.update((m, n, "BDF2", solver, i) for m in models for n in grids
                    for solver, count in repeats.items() for i in range(1, count+1))
    for data in runs, histories:
        check(set(data) == expected, f"Missing or unexpected runs: {set(data) ^ expected}")
    counts, ffts = defaultdict(list), defaultdict(list)
    for ident, meta in runs.items():
        model, n, phase, method, _ = ident
        be = phase == "BE"
        startup = runs[model, n, "BE", "ADMM", 1]
        tol = BE_TOL if be else (LEGACY_TOL if legacy else TOL)
        if not legacy:
            check(float(meta["tolerance"]) == tol, f"Wrong tolerance: {ident}")
        if not be:
            check(meta["history_sha256"] == startup["history_sha256"] and
                  meta["initial_sha256"] == startup["final_sha256"], f"Different history: {ident}")
        check(meta["accepted"] == "1" and meta["stop_reason"] == "converged", f"Rejected: {ident}")
        rows = histories[ident]
        check(0 < len(rows) <= 161, f"Missing history or cap exceeded: {ident}")
        for k, row in enumerate(rows):
            check(int(row["k"]) == k, f"Missing or duplicate iteration: {ident} at {k}")
            value = float(row["grid_residual" if legacy and not be else "R_h"])
            check(isfinite(value) and value >= 0, f"Invalid norm: {ident} at {k}")
            passed = value <= tol
            check(passed == (k == len(rows)-1), f"Wrong first crossing: {ident} at {k}")
            if legacy and not be:
                check(float(row["absolute_tolerance"]) == LEGACY_TOL and
                      int(row["threshold_reached"]) == int(row["accepted"]) == int(passed),
                      f"Mismatch in stopping test: {ident} at {k}")
        check(int(meta["iterations"]) == k, f"Recorded count differs: {ident}")
        if not legacy:
            check(float(meta["R_h"]) == value and float(rows[0]["R_h"]) <= 1+1e-12,
                  f"Inconsistent normalized residual: {ident}")
        if not be:
            counts[model, n, method].append(k)
            prefix = "solver_" if legacy else ""
            ffts[model,n,method].append(int(row[prefix+"forward_fft"])+int(row[prefix+"inverse_fft"]))
    if legacy:
        for item in counts:
            check(len(set(counts[item])) == len(set(ffts[item])) == 1,
                  f"Different iteration or FFT counts across archived repeats: {item}")
    print(f"Verified {len(models)*len(grids)} BE histories,"
          f" {sum(map(len, counts.values()))} BDF2 solves, {len(counts)} medians.")
    return counts


def write_table(out, models, grids, repeats, counts):
    lines = [r"\begin{tabular}{@{}l"+"c"*len(grids)+r"@{}}", r"\hline",
             "Model & "+" & ".join(f"$N={n}$" for n in grids)+r" \\", r"\hline"]
    with (out / "mesh.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["model", "N", *repeats])
        for model in models:
            cells = []
            for n in grids:
                values = [median(counts[model, n, method]) for method in repeats]
                writer.writerow([model, n, *values])
                cells.append("/".join(map(str, values)))
            lines.append(LABELS[model]+" & "+" & ".join(cells)+r" \\")
    lines.extend([r"\hline", r"\end{tabular}"])
    result = "\n".join(lines)+"\n"
    (out / "mesh.tex").write_text(result, encoding="utf-8")
    print(result)
    return result


def paired_table(out, models, grids, counts, histories, legacy=False):
    """Fit the first repeat, as in the plot, before the threshold crossing."""
    methods = ("ADMM", "SecADMM")
    tex = [r"\begin{tabular}{@{}l|" + "c"*len(grids) + r"|cc@{}}\hline",
           r" & \multicolumn{" + str(len(grids)) + r"}{c|}{Iterations, ADMM / SecADMM}"
           r" & \multicolumn{2}{c}{Range of $q_{\rm obs}$}\\",
           "Model & " + " & ".join(f"$N={n}$" for n in grids) + r" & ADMM & SecADMM\\\hline"]
    with (out/"mesh_pair.csv").open("w", encoding="utf-8", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["model","N","method","iterations","repeat","fit_first","fit_last","q_obs"])
        for model in models:
            factors = defaultdict(list)
            cells = [LABELS[model]]
            for n in grids:
                ks = []
                for method in methods:
                    r = histories[model,n,"BDF2",method,1]
                    k = len(r)-1
                    ks.append(str(median(counts[model,n,method])))
                    q = None
                    if k >= 3:
                        # Centered indices sum to zero, so the intercept cancels.
                        column = "grid_residual" if legacy else "R_h"
                        keep = [(i-k/2, log(float(r[i][column]))) for i in range(1,k)]
                        q = exp(sum(j*g for j,g in keep)/sum(j*j for j,g in keep))
                        factors[method].append(q)
                    w.writerow([model,n,method,k,1,1 if q else "",k-1 if q else "",q])
                cells.append("/".join(ks))
            for method in methods:
                q = factors[method]
                if len(q) != len(grids):
                    cells.append("--")
                    continue
                digits = 5 if max(q) < .01 else (4 if max(q)-min(q)<.001 else 3)
                cells.append(f"{min(q):.{digits}f}--{max(q):.{digits}f}")
            tex.append(" & ".join(cells) + r" \\")
    tex.append(r"\hline\end{tabular}")
    (out/"mesh_pair.tex").write_text("\n".join(tex)+"\n", encoding="utf-8")


def refinement_table(out, path, legacy=False):
    """Range over N of the largest count, with and without startup."""
    data = read(path)
    tol, residual = (LEGACY_TOL,"max_grid_residual") if legacy else (TOL,"max_R_h")
    tex = [r"\begin{tabular}{@{}lcc|cccc@{}}\hline",
           r"Model & $T$ & $N$ & $J=100$ & $200$ & $400$ & $800$\\\hline"]
    def span(rows, column):
        a = [int(r[column]) for r in rows]
        return str(min(a)) if min(a)==max(a) else f"{min(a)}--{max(a)}"
    for key, name in LABELS.items():
        grids = [32,64,128,256] if key == "PFC" else [64,128,256]
        T = {"PFC":12.5, "SS":1, "NSS1":.4, "NSS2":.4}[key]
        cells = [name, str(T), ", ".join(map(str, grids))]
        for j in (100,200,400,800):
            if key != "PFC" and j == 800:
                cells.append("--")
                continue
            rows = [r for r in data if r["model"]==key and int(r["steps"])==j]
            check(sorted(int(r["N"]) for r in rows)==grids and
                  all(float(r["T"])==T and float(r["delta"])==tol and
                      0 <= float(r[residual]) <= tol and
                      int(r["K_max"])==max(int(r["K_BE"]),int(r["K_max_BDF2"])) for r in rows),
                  f"Inconsistent refinement records for {key}, {j}")
            cells.append(span(rows,"K_max") + " / " + span(rows,"K_max_BDF2"))
        tex.append(" & ".join(cells) + r" \\")
    tex.append(r"\hline\end{tabular}")
    (out/"refinement.tex").write_text("\n".join(tex)+"\n",encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--joint", type=Path, help="also summarize the separate fixed-final-time CSV")
    parser.add_argument("--check", type=Path, help="compare with a manuscript table file")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--exe", type=Path, help="run a fresh normalized experiment")
    mode.add_argument("--archive", type=Path, help="read another normalized archive")
    mode.add_argument("--legacy-absolute", action="store_true", help="audit the old absolute records only")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--fresh-be", action="store_true", help="regenerate shared BE fields instead of importing verified inputs")
    parser.add_argument("--smoke", action="store_true", help="fresh SS 32 x 32 only, one run per method")
    args = parser.parse_args()
    if args.smoke and not args.exe:
        parser.error("--smoke requires --exe")
    out = args.out.resolve()
    if out == HERE or (args.legacy_absolute and out == DEFAULT):
        parser.error("Choose a separate location for the table.")
    if args.check and args.check.resolve() == out / "mesh.tex":
        parser.error("Choose a separate output directory to protect the comparison file.")
    out.mkdir(parents=True, exist_ok=True)
    models = ["SS"] if args.smoke else list(LABELS)
    grids = (32,) if args.smoke else GRIDS
    repeats = LEGACY_REPEATS if args.legacy_absolute else REPEATS
    if args.exe:
        check(not any((out / name).exists() for name in ("runs.csv.gz","be.csv.gz","bdf2.csv.gz")),
              f"An archive already exists in {out}")
        runs, histories = recompute(args.exe, out, models, grids, repeats, args.threads, args.fresh_be)
    else:
        runs, histories = archive(HERE if args.legacy_absolute else args.archive or DEFAULT)
    counts = verify(runs, histories, models, grids, repeats, args.legacy_absolute)
    if args.exe:
        save_archive(out, runs, histories)
    result = write_table(out, models, grids, repeats, counts)
    paired_table(out, models, grids, counts, histories, args.legacy_absolute)
    if args.joint:
        refinement_table(out, args.joint, args.legacy_absolute)
    if args.check:
        check(result.strip() == args.check.read_text(encoding="utf-8-sig").strip(),
              f"Table differs from {args.check}")
        print("The table matches", args.check)


if __name__ == "__main__":
    main()
