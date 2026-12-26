"""Regenerate the cost and long-trajectory tables from recorded data only."""
import argparse
import csv
import math
from pathlib import Path
from statistics import median
from zipfile import ZipFile

from paper_tables import read, spatial_residual, spatial_rows, write
from reproduce import cases, measures, methods, read as read_run, tag

SOLVERS = ("ADMM", "SecADMM", "PSD")
FILMS = ("SS", "NSS2", "PFC")


def cpu_table(out, archive, timed):
    """Process CPU seconds for the same 2D runs as the wall-time table."""
    # The 3D drivers only recorded elapsed time. Never infer CPU time from
    # elapsed time or the number of OpenMP threads.
    totals = {}
    for run in timed:
        case, method, repeat = run["case"], run["method"], int(run["repeat"])
        key = f"{case}_{method}_{repeat}"
        steps = read_run(archive, key, "e11_steps")
        history = read_run(archive, key, "time_history")
        assert len(steps) == len(history) == 100
        values = []
        for j, (s, h) in enumerate(zip(steps, history), 1):
            assert int(s["step"]) == int(h["step"]) == j
            cpu = float(s["total_cpu_seconds"])
            assert math.isfinite(cpu) and cpu >= 0
            assert cpu == float(h["solve_cpu_seconds"])
            values.append(cpu)
        totals[case, method, repeat] = math.fsum(values)

    records, rows = [], []
    for case in cases:
        groups = [[totals[case, method, r] for r in range(1, 6)] for method in methods]
        a, s, p = map(median, groups)
        assert min(a, s, p) > 0
        cells = []
        for solver, times in zip(SOLVERS, groups):
            low, mid, high = min(times), median(times), max(times)
            records.append([case, *tag(case), solver, *times, low, mid, high, mid/s])
            cells.append(rf"{mid:.2f}\,[{low:.2f}--{high:.2f}]")
        rows.append([*tag(case), *cells, f"{a/s:.2f}", f"{p/s:.2f}"])

    with (out / "cpu.csv").open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "model", "scheme", "solver",
                         *(f"cpu_seconds_{r}" for r in range(1, 6)),
                         "cpu_min_s", "cpu_median_s", "cpu_max_s", "median_over_secadmm"])
        writer.writerows(records)
    write(out / "cpu.tex", "llcccrr",
          r"& & \multicolumn{3}{c}{Process CPU time (s)} & \multicolumn{2}{c}{Ratio}\\"
          "\n" r"Model & Scheme & ADMM & SecADMM & PSD & $C_A/C_S$ & $C_P/C_S$",
          rows + [[]])


def cost_tables(out, results, data=None):
    if data is None:
        data = Path(__file__).with_name("data")
    # The two batches use different residual representations and time windows.
    # Every ratio below is internal to a single row and uses unrounded medians.
    summary = []
    with ZipFile(data / "timed.zip") as z:
        timed = measures(z)
        assert len(timed) == 90
        cpu_table(out, z, timed)
    rows = []
    for case in cases:
        counts, ffts, times = [], [], []
        for i, method in enumerate(methods):
            group = sorted((r for r in timed if r["case"] == case and r["method"] == method),
                           key=lambda r: int(r["repeat"]))
            assert [int(r["repeat"]) for r in group] == [1, 2, 3, 4, 5]
            assert all(r["counts"] == group[0]["counts"] and r["fft"] == group[0]["fft"]
                       for r in group)
            counts.append(sum(group[0]["counts"]))
            ffts.append(group[0]["fft"])
            ts = [r["seconds"] for r in group]
            times.append(median(ts))
            rows.append([*(tag(case) if not i else ("", "")), SOLVERS[i],
                         *(f"{t:.3f}" for t in ts)])
        rows.append([])
        summary.append((*tag(case), counts, ffts, times))
    write(out / "repeats_2d.tex", "lll|rrrrr",
          "Model & Scheme & Solver & 1 & 2 & 3 & 4 & 5", rows)

    folder = (results / "normalized" if results.name == "results" else results) / "E16"
    raw = read(folder / "mbe/runs.csv") + [dict(model="PFC", **r) for r in read(folder / "frozen/runs.csv")]
    combined = spatial_rows(folder)
    rows = []
    for m in FILMS:
        for n in (32, 64, 128):
            counts, ffts, times = [], [], []
            label = "NSS" if m == "NSS2" else m
            for i, method in enumerate(SOLVERS):
                def match(r):
                    return r["model"] == m and int(r["N"]) == n and r["method"] == method
                group = sorted((r for r in raw if match(r) and int(r["repeat"])),
                               key=lambda r: int(r["repeat"]))
                assert [int(r["repeat"]) for r in group] == [1, 2, 3]
                ref, = [r for r in combined if match(r)]
                assert all(int(r["threads"]) == 8 and r["iterations"] == ref["iterations"]
                           and r["fft"] == ref["fft"]
                           and float(r["denominator"]) == float(ref["denominator"])
                           and 0 <= float(r["R_h"]) <= 1e-8 for r in group)
                assert max(float(r["R_h"]) for r in group) == float(ref["max_R_h"])
                counts.append(int(ref["iterations"]))
                ffts.append(int(ref["fft"]))
                ts = [float(r["seconds"]) for r in group]
                times.append(median(ts))
                assert abs(times[-1] - float(ref["seconds"])) < 1e-9
                rows.append([label if not i else "", str(n) if not i else "", method,
                             *(f"{t:.5f}" for t in ts), spatial_residual(ref)])
            rows.append([])
            summary.append((label, str(n), counts, ffts, times))
    write(out / "repeats_3d.tex", "lrl|rrr|r",
          r"Model & $N$ & Solver & 1 & 2 & 3 & $\max R_h^{(k_2)}$", rows)
    entries = []
    for i, (m, case, counts, ffts, times) in enumerate(summary):
        if i in (0, 6):
            text = ("Two dimensions, 100 time steps" if not i
                    else "Three dimensions, first BDF2 step on $N^3$ cells")
            entries.append([r"\multicolumn{13}{c}{" + text + "}"])
            entries.append([])
        a, s, p = times
        print(m, case, counts, ffts, "times", times, "ratios", a/s, p/s)
        fmt = ".1f" if i < 6 else ".3f"
        entries.append([m, case, *map(str, counts), *map(str, ffts),
                        *(format(t, fmt) for t in times), f"{a/s:.2f}", f"{p/s:.2f}"])
        if i in (5, 8, 11, 14):
            entries.append([])
    write(out / "efficiency.tex", "ll|rrr|rrr|rrr|rr",
          r"& & \multicolumn{3}{c|}{Iterations} & \multicolumn{3}{c|}{FFTs} & "
          r"\multicolumn{3}{c|}{Median time (s)} & \multicolumn{2}{c}{Speedup}\\"
          "\n" r"Model & Case & A & S & P & A & S & P & $t_A$ & $t_S$ & $t_P$ & $t_A/t_S$ & $t_P/t_S$",
          entries)


def long_tables(out, results):
    root = results / "E15"
    summary = read(root / "analysis/statistics.csv")
    blocks = read(root / "analysis/blocks.csv")
    runs = ["SS_N256_S1000", "NSS2_N256_S5000", "PFC_N256_S1000"]
    rows = []
    for run, label in zip(runs, ("SS", "NSS", "PFC")):
        r, = [x for x in summary if x["run"] == run]
        b = sorted((x for x in blocks if x["run"] == run), key=lambda x: int(x["step_first"]))
        assert len(b) * 100 == int(r["steps"]) and int(r["zero_count"]) == 0
        rows.append([label, r["steps"], f'{float(r["T"]):g}', r["K_BE"], r["K_max_BDF2"],
                     f'{float(r["K_avg"]):.3f}', *(f'{float(x["K_avg"]):.2f}' for x in (b[0], b[-1]))])
    write(out / "long_counts.tex", "lrr|rrr|rr",
          r"Model & $J$ & $T$ & $k_1$ & $\max_{j\ge2} k_j$ & $\bar K$ & First & Last", rows + [[]])
    pairs = [read(root / "paired" / (m + ".csv")) for m in FILMS]
    rows = []
    for flag, label in enumerate(("Zero multiplier", "History prediction")):
        totals = []
        for paired in pairs:
            group = [v for v in paired if int(v["with_prediction"]) == flag]
            assert len({r["step"] for r in group}) == len(group) == 15
            assert all(int(v["accepted"]) and v['criterion']=='R_h' and float(v['tolerance'])==1e-8
                       and 0 <= float(v['final']) <= 1e-8 for v in group)
            totals.append(sum(int(v["iterations"]) for v in group))
        rows.append([label, *map(str, totals), str(sum(totals))])
    write(out / "long_prediction.tex", "lrrrr", "Initialization & SS & NSS & PFC & Total", rows + [[]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    base = Path(__file__).resolve().parents[1] / "results" / "normalized"
    parser.add_argument("--out", type=Path, default=base / "figures")
    parser.add_argument("--data", type=Path, help="directory containing the matching timed.zip")
    args = parser.parse_args()
    data = args.data or (args.out / "data" if (args.out / "data/timed.zip").is_file()
                         else Path(__file__).with_name("data"))
    args.out.mkdir(parents=True, exist_ok=True)
    cost_tables(args.out, base, data)
    long_tables(args.out, base)
