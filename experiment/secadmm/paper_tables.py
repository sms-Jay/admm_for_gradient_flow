"""Rebuild supplementary tables from E14 and E16 records, without a solve."""
import argparse
import csv
from math import isclose
from pathlib import Path

SOLVERS = ("ADMM", "SecADMM", "PSD")
LABEL = {"SS": "SS", "PFC": "PFC", "NSS1": r"NSS ($\beta=1$)", "NSS2": r"NSS ($\beta=2$)"}


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, layout, heading, rows):
    with path.open("w", encoding="ascii") as out:
        print(r"\begin{tabular}{@{}" + layout + r"@{}}\hline", file=out)
        print(heading + r"\\\hline", file=out)
        for row in rows:
            print(" & ".join(row) + r"\\" if row else r"\hline", file=out)
        print(r"\end{tabular}", file=out)


def rate(row):
    if row["fit_status"] != "fitted":
        return "--"
    assert int(row["first_k"]) == 1 and int(row["last_k"]) >= 3
    return f'{float(row["q_obs"]):.4f} ({row["last_k"]})'


def tolerances(root):
    folder = root / "E14/summary"
    raw = read(folder / "rates.csv")
    values = {(v["model"], int(v["N"]), int(v["step"]), v["solver"]): v for v in raw}
    assert len(values) == len(raw) == 144
    for group, models in (("a", ("SS", "NSS1")), ("b", ("NSS2", "PFC"))):
        rows = []
        for model in models:
            for n in (64, 128, 256, 512):
                for j in (2, 50, 100):
                    row = [LABEL[model] if n == 64 and j == 2 else "", str(n) if j == 2 else "", str(j)]
                    rows.append(row + [rate(values[model, n, j, s]) for s in SOLVERS])
            rows.append([])
        write(folder / f"rates_{group}.tex", "lrr|rrr", r"Model & $N$ & $j$ & ADMM & SecADMM & PSD", rows)
    hits = read(folder / "first_hits.csv")
    assert len(hits) == 144 * 9
    assert all("R_h_hit" in h and (h["status"] != "reached" or
               0 <= float(h["R_h_hit"]) <= float(h["delta"])) for h in hits)
    rows = []
    for p in range(2, 11):
        group = [v for v in hits if int(v["exponent"]) == p]
        problems = {(v["model"], v["N"], v["step"]) for v in group}
        assert len(group) == 144 and len(problems) == 48
        arrived = [{(v["model"], v["N"], v["step"]) for v in group
                    if v["solver"] == s and v["status"] == "reached"} for s in SOLVERS]
        common = set.intersection(*arrived)
        subset = [v for v in group if (v["model"], v["N"], v["step"]) in common]
        assert all(v["status"] == "reached" for v in subset)
        totals = [str(sum(int(v[key]) for v in subset if v["solver"] == s))
                  for key in ("k", "solver_fft") for s in SOLVERS]
        rows.append([str(p), "/".join(str(len(a)) for a in arrived), str(len(common)),
                     "/".join(totals[:3]), "/".join(totals[3:])])
    write(folder / "matched.tex", "rcr|cc",
          r"$p$ & Reached & Shared & Iterations & FFTs", rows + [[]])


def spatial_rows(folder):
    """Check the normalized batch and the order used for grouped headings."""
    values = read(folder / "combined.csv")
    expected = [(model, n, s) for model in ("SS", "NSS2", "PFC")
                for n in (32, 64, 128) for s in SOLVERS]
    if [(v["model"], int(v["N"]), v["method"]) for v in values] != expected:
        raise ValueError("Missing or misordered E16 rows")
    for i, v in enumerate(values):
        initial = float(v["initial_norm"])
        scale = max(1., initial)
        if (initial != float(values[i-i%3]["initial_norm"]) or scale != float(v["denominator"])
                or not 0 <= float(v["max_R_h"]) <= 1e-8
                or not isclose(float(v["max_residual"])/scale, float(v["max_R_h"]), rel_tol=1e-14)):
            raise ValueError(f"Invalid E16 normalization: {v}")
    return values


def spatial_residual(row):
    a, e = format(float(row["max_R_h"]), ".2e").split("e")
    return r"$" + a + r"\times10^{" + str(int(e)) + r"}$"


def spatial(root):
    values = spatial_rows(root / "E16")
    rows = []
    for i, v in enumerate(values):
        rows.append([LABEL[v["model"]] if i % 9 == 0 else "", v["N"] if i % 3 == 0 else "",
                     v["method"], v["iterations"], v["fft"], format(float(v["seconds"]), ".4f"),
                     format(float(v["peak_MiB"]), ".1f"), spatial_residual(v),
                     format(float(v["ns_per_K_M_log2M"]), ".2f") if int(v["iterations"]) else "--"])
        if i % 9 == 8:
            rows.append([])
    write(root / "E16/costs.tex", "lrl|rrrrrr",
          r"Model & $N$ & Method & $k_2$ & FFTs & s & MiB & $\max R_h^{(k_2)}$ & ns", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1] / "results/normalized")
    parser.add_argument("--only", choices=("E14", "E16"), help="rebuild one table set independently")
    args = parser.parse_args()
    if args.only != "E16":
        tolerances(args.root)
    if args.only != "E14":
        spatial(args.root)
