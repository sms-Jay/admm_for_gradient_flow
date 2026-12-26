"""Verify all normalized stopping histories and rebuild the two supplementary studies."""

import argparse
import json
import math
from pathlib import Path

from advance import DEFAULT, EXPONENTS, GRIDS, HISTORY_P, MODELS, cases, record
from summarize import check, close, parse, read, save

LABEL = dict(SS="SS", NSS1=r"NSS ($\beta=1$)", NSS2=r"NSS ($\beta=2$)", PFC="PFC")


def normalizer(row):
    """Recover the divisor from an accepted absolute/normalized pair, never from R(0)=1."""
    initial, final = row["initial_R_h"], row["R_h"]
    if final > 0:
        d = row["maintained_residual"] / final
    elif initial < 1-1.e-12:
        d = 1.
    elif row["reconstruction_R_h"] > 0:
        # The solver applies the same divisor to the extra terminal diagnostic.
        d = row["grid_residual"] / row["reconstruction_R_h"]
    else:
        raise ValueError("No nonzero absolute/normalized pair to determine d_j")
    check(math.isfinite(d) and d >= 1 - 1.e-12, "Invalid normalization scale")
    d = max(d, 1.)
    close(d*final, row["maintained_residual"], "maintained residual", 0.)
    close(d*row["reconstruction_R_h"], row["grid_residual"], "diagnostic residual", 0.)
    return d


def audit(path, entry, args):
    case = entry["case"]
    info = record(path, args, entry["sha256"])
    check(info["exit"] == entry["exit"] == 0, f"Unsuccessful trajectory in {path}")
    result, rows, _ = parse(path/"data", "control", normalized=True)
    delta = args["tolerance"]
    p = round(-math.log10(delta))
    check(len(rows) == 100 and 10.**(-p) == delta and result["max_R_h"] <= delta, case)
    model, n = result["model"], result["N"]
    check(model == case.split("_")[0] and n == args["nx"] == args["ny"], case)
    close(result["T"], args["final_time"], "time interval")
    for r in rows:
        j = r["step"]
        check(r["predictor_layers"] == (min(3, j) if j > 1 and r["K"] else 0),
              f"Unexpected predictor at {case}, level {j}")
        d = normalizer(r)
        r.update(case=case, model=model, N=n, tau=result["tau"], p=p, delta=delta,
                 d=d, r0=d*r["initial_R_h"])
    result.update(case=case, p=p, from_E13=int(entry["from_E13"]),
                  max_d=max(r["d"] for r in rows),
                  max_BDF2_change=max(r["delta_scheme"] for r in rows[1:]))
    return result, rows


def scientific(x):
    mantissa, exponent = f"{x:.2e}".split("e")
    return "$"+mantissa+r"\times10^{"+str(int(exponent))+"}$"


def write(out, name, lines):
    (out/(name+".tex")).write_text("\n".join(lines+[r"\end{tabular}", ""]), encoding="ascii")


def histories(out, summary):
    """The original 3 x 3 PFC and MBE panels use p=4,6,8 only."""
    groups = ([(m, LABEL[m], "") for m in MODELS[:3]],
              [("PFC", r"PFC ($1/"+str(d)+"$)", "" if d == 8 else f"_dt{d}")
               for d in (8, 16, 32)])
    for i, models in enumerate(groups):
        lines = [r"\begin{tabular}{@{}lrr|rrrr@{}}\hline",
                 r"Model & $N$ & $p$ & $K/Z$ & $A$ & $D$ & $\max_j R_h^{(k_j)}$\\\hline"]
        for model, label, suffix in models:
            for n in GRIDS:
                for p in HISTORY_P:
                    s = summary[f"{model}_N{n}_p{p}{suffix}"]
                    cells = [label if n==64 and p==4 else "", str(n) if p==4 else "", str(p),
                             f"{s['K_max']}/{s['zero_count']}", scientific(s["max_maintained_residual"]),
                             f"{s['max_d']:.1f}", scientific(s["max_R_h"])]
                    lines.append(" & ".join(cells)+r" \\")
            lines.append(r"\hline")
        write(out, "history"+str(i), lines)


def tables(out, joint, summary):
    maxima = {(int(r["N"]),int(r["steps"])):r["K_max"] for r in joint if r["model"]=="PFC"
              and float(r["delta"])==1e-8 and 0<=float(r["max_R_h"])<=1e-8}
    check(len(maxima) == 16, "Expected 16 normalized PFC refinement records")
    compact = [r"\begin{tabular}{@{}c|cccc|l|cccccc@{}}\hline",
               r"\multicolumn{5}{c|}{PFC, $\delta=10^{-8}$} & "
               r"\multicolumn{7}{c}{Uniform grid, $N=64$, $\delta=10^{-p}$}\\",
               r"$N$ & $\tau=\frac18$ & $\frac1{16}$ & $\frac1{32}$ & $\frac1{64}$ & "
               r"Model & $p=3$ & $4$ & $5$ & $6$ & $7$ & $8$ \\ \hline"]
    details = [r"\begin{tabular}{@{}lr|rrrrrr@{}}\hline",
               r"Model & $p$ & $\bar K$ & $\bar K_+$ & $Z$ & $A$ & $D$ & $\max_j R_h^{(k_j)}$\\\hline"]
    for n, model in zip((32,*GRIDS), MODELS):
        counts = [str(n)]+[maxima[n, j] for j in (100,200,400,800)]+[LABEL[model]]
        for p in EXPONENTS:
            s = summary[f"{model}_N64_p{p}"]
            counts.append(str(s["K_max"]))
            cells = [LABEL[model] if p==3 else "", str(p), f"{s['K_avg']:.2f}",
                     f"{s['K_avg_positive']:.2f}" if s["zero_count"] < 100 else "--",
                     str(s["zero_count"]), scientific(s["max_maintained_residual"]),
                     f"{s['max_d']:.1f}", scientific(s["max_R_h"])]
            details.append(" & ".join(cells)+r" \\")
        details.append(r"\hline")
        compact.append(" & ".join(counts)+r" \\")
    compact.append(r"\hline")
    write(out, "stopping", compact)
    write(out, "stopping_details", details)


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--results", type=Path, default=DEFAULT)
    cmd.add_argument("--out", type=Path)
    cmd.add_argument("--joint", type=Path, help="Normalized E13/analysis/statistics.csv")
    args = cmd.parse_args()
    base = args.results/"stopping"
    out = args.out or base/"analysis"
    manifest = json.loads((base/"manifest.json").read_text())
    check(len({(x["sha256"],x["threads"]) for x in manifest}) == 1,
          "Mixed executables or thread counts")
    plan = {key:(cfg,old) for key,cfg,old in cases(manifest[0]["threads"])}
    check(len(manifest) == len(plan) == 90 and {x["case"] for x in manifest} == set(plan),
          "Missing or repeated trajectories")
    summary, levels = {}, []
    for entry in manifest:
        key = entry["case"]
        cfg, old = plan[key]
        relative = "E13/"+old if entry["from_E13"] else "stopping/"+key
        check(entry["path"] == relative, f"Unexpected source path at {key}")
        summary[key], rows = audit(args.results/relative, entry, cfg)
        levels.extend(rows)
    save(out/"statistics.csv", list(summary.values()))
    save(out/"levels.csv", levels)
    histories(out, summary)
    tables(out, read(args.joint or args.results/"E13/analysis/statistics.csv"), summary)
    print("Verified", len(levels), "accepted levels in", len(summary), "trajectories.")
    print("Shared with E13:", sum(s["from_E13"] for s in summary.values()))
    for title, subset in (("SM histories", [s for s in summary.values() if s["p"] in HISTORY_P]),
                          ("SM N=64", [s for s in summary.values() if s["N"]==64 and "_dt" not in s["case"]])):
        print(title, len(subset), "runs,", sum(s["zero_count"] for s in subset), "zero counts.")
        for name in ("max_mean_drift","max_mass_drift","max_d","max_BDF2_change","max_certificate_excess"):
            print(name, max(s[name] for s in subset))


if __name__ == "__main__":
    main()
