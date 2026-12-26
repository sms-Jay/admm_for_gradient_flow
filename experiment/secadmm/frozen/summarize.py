"""Check the frozen solves and export the figure and LaTeX tables."""
import argparse
import csv
from pathlib import Path
from statistics import median

MODELS = ["SS", "NSS1", "NSS2", "PFC"]
NAMES = ["SS", r"NSS ($\beta=1$)", r"NSS ($\beta=2$)", "PFC"]
N = [64, 128, 256]
STEPS = [2, 50, 100]
MODES = [(0, 0), (1, 0), (0, 1), (1, 1)]


def read(path):
    with path.open(newline="") as fp:
        return list(csv.DictReader(fp))


def write(path, rows):
    with path.open("w", newline="") as fp:
        out = csv.DictWriter(fp, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def tabular(path, head, rows, align):
    body = [r"\begin{tabular}{@{}" + align + r"@{}}", r"\hline",
            head + r" \\", r"\hline", *[" & ".join(r) + r" \\" for r in rows],
            r"\hline", r"\end{tabular}"]
    path.write_text("\n".join(body) + "\n", encoding="ascii")


def load_trajectories(root):
    frozen, tails = {}, []
    for n in N:
        directory = root / f"N{n}"
        path = read(directory / "trajectory.csv")
        history = read(directory / "continuation.csv")
        assert len(path) == 4 * 100 and len(history) == 4 * 3 * 33
        for m in MODELS:
            series = [r for r in path if r["model"] == m]
            assert [int(r["step"]) for r in series] == list(range(1, 101))
            assert all(int(r["N"]) == n and r["status"] == "converged"
                       and float(r["normalized_internal"]) <= 1.e-8 for r in series)
            for j in STEPS:
                seq = [r for r in history if r["model"] == m and int(r["step"]) == j]
                assert [int(r["k"]) for r in seq] == list(range(33))
                assert all(int(r["N"]) == n and r["accepted"] == "0"
                           and float(r["grid"]) > 0. for r in seq)
                scale = max(1.,float(seq[0]["internal"]))
                assert all(float(r["scale"])==scale and float(r["tolerance"])==1e-8
                           and abs(float(r["R_h"])-float(r["internal"])/scale)<1e-14
                           and int(r["threshold_reached"])==(float(r["R_h"])<=1e-8) for r in seq)
                frozen[m, n, j] = [float(r["R_h"]) for r in seq]
                tails.append(dict(model=m, N=n, step=j,
                                  grid_tail=median(float(r["grid"]) for r in seq[-6:]),
                                  internal_tail=median(float(r["internal"]) for r in seq[-6:])))
    write(root / "tail_medians.csv", tails)
    return frozen


def make_tables(root, out, frozen):
    data = read(root / "N128" / "replays.csv")
    assert len(data) == 12 * 24
    assert all(r["status"] == "converged" and int(r["N"]) == 128 and
               0 <= float(r["R_h"]) <= 1.e-8 and r["first"] == r["sweeps"]
               and float(r["scale"])>=1 and abs(float(r["internal"])/float(r["scale"])-float(r["R_h"])) < 1e-14
               for r in data)
    print("Maximum final difference between the two norms:",
          max(abs(float(r["internal"]) - float(r["grid"])) for r in data))
    ablation_rows, by_step, paired_rows, stats, paired = [], [], [], [], []
    for m, label in zip(MODELS, NAMES):
        totals = [label]
        controls = [r for r in data if r["model"] == m]
        sec = [r for r in controls if r["solver"] == "SecADMM"]
        for a, b in MODES:
            group = [r for r in sec if int(r["secant"]) == a and int(r["predictor"]) == b]
            runs = [[r for r in group if int(r["repeat"]) == i] for i in range(1, 6)]
            times = [1e3 * sum(float(r["seconds"]) for r in trial) for trial in runs]
            assert all([int(r["step"]) for r in trial] == STEPS for trial in runs)
            for trial in runs:
                for ref, r in zip(runs[0], trial):
                    assert all(r[key] == ref[key] for key in
                               ["sweeps", "grid", "updates", "clipped", "tiny", "predictions"])
                    if a and b:
                        seq = frozen[m, 128, int(r["step"])]
                        k = next(i for i, value in enumerate(seq) if value <= 1.e-8)
                        assert k == int(r["sweeps"]) and abs(seq[k]-float(r["R_h"]))<1e-14
            counts = [int(r["sweeps"]) for r in runs[0]]
            k = sum(counts)
            updates, clips, tiny = (sum(int(r[key]) for r in runs[0])
                                    for key in ["updates", "clipped", "tiny"])
            assert updates == k * a
            t = median(times)
            totals.append(f"{k}/{t:.1f}")
            by_step.append([label if (a, b) == MODES[0] else "", str(a), str(b),
                            *map(str, counts), f"{t:.1f}",
                            f"{clips}/{updates}" if updates else "--",
                            f"{tiny}/{updates}" if updates else "--"])
            stats.append(dict(model=m, secant=a, prediction=b, k2=counts[0],
                              k50=counts[1], k100=counts[2], total=k,
                              ms_min=min(times), ms_median=t, ms_max=max(times),
                              secant_updates=updates, projections=clips, freezes=tiny))
        ablation_rows.append(totals)
        for j in STEPS:
            group = [r for r in controls if int(r["step"]) == j and r["repeat"] == "1"]
            base = (17 / 8) ** .5 if m == "NSS2" else 1.
            admm = sorted([r for r in group if r["solver"] == "ADMM"],
                          key=lambda r: float(r["rho"]))
            assert [float(r["rho"]) for r in admm] == [base * x for x in (.5, 1., 2.)]
            other = [next(r for r in group if r["secant"] == r["predictor"] == "1"),
                     next(r for r in group if r["solver"] == "PSD")]
            selected = admm + other
            paired.extend(selected)
            paired_rows.append([label if j == 2 else "", str(j),
                                *[r["sweeps"] for r in selected]])
    write(root / "ablation_summary.csv", stats)
    write(root / "paired_summary.csv", paired)
    head = r"Model & Fixed & Secant & Prediction & Both"
    tabular(out / "ablation.tex", head, ablation_rows, "lcccc")
    head = r"Model & S & P & $j=2$ & $50$ & $100$ & ms & Clip & Tiny"
    tabular(out / "ablation_steps.tex", head, by_step, "lcccccrcc")
    head = r"Model & $j$ & $\rho_0/2$ & $\rho_0$ & $2\rho_0$ & SecADMM & PSD"
    tabular(out / "paired.tex", head, paired_rows, "lcccccc")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?",
                        default=Path(__file__).resolve().parents[2] / "results" / "normalized" / "frozen")
    args = parser.parse_args()
    out = args.root / "figures"
    out.mkdir(exist_ok=True)
    frozen = load_trajectories(args.root)
    make_tables(args.root, out, frozen)


if __name__ == "__main__":
    main()

