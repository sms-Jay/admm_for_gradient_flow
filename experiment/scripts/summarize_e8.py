"""Summarize the E8 common-residual tests and stricter diagnostic probes."""

import argparse
import csv
from dataclasses import dataclass
from itertools import product
import math
from pathlib import Path, PureWindowsPath
from statistics import median
import sys


GRIDS = (32, 64, 128, 256, 512)
TAUS = {"SS": ("0.04", "0.01", "0.0025"), "PFC": ("0.5", "0.125", "0.03125")}
METHODS = {"ADMM": "ADMM", "ADMM_J": "ADMM-Search"}
TOLERANCES = {"startup": 1e-10, "main": 1e-8, "probe": 1e-15}
CAPS = {"startup": 160, "main": 160, "probe": 110}
TAIL_LENGTH = 20

METRICS = (
    "case_id", "model", "N", "tau", "method", "method_label", "tolerance",
    "max_iterations", "source_sha256", "status", "report_status", "accepted",
    "threshold_reached", "common_iterations", "verified_R_h", "iterations",
    "initial_R_h", "min_R_h", "final_R_h", "reconstruction_R_h",
    "forward_fft", "inverse_fft", "total_fft", "common_seconds", "solve_seconds",
    "history_samples", "finite_residual_samples", "tail_samples", "tail_min_R_h",
    "tail_median_R_h", "tail_max_R_h", "stop_reason", "issue",
)


@dataclass(frozen=True)
class Case:
    model: str
    size: int
    tau: str
    kind: str
    method: str = ""

    @property
    def prefix(self):
        return f"E8_{self.model}_N{self.size:04d}_tau{self.tau.replace('.', 'p')}"

    @property
    def startup_id(self):
        return f"{self.prefix}_BE"

    @property
    def case_id(self):
        if self.kind == "startup":
            return self.startup_id
        suffix = "_probe" if self.kind == "probe" else ""
        return f"{self.prefix}_{self.method}{suffix}"


def expected_cases():
    startup = []
    main = []
    probes = []
    for model, taus in TAUS.items():
        startup.extend(Case(model, n, tau, "startup") for n, tau in product(GRIDS, taus))
        main.extend(Case(model, n, tau, "main", method)
                    for n, tau, method in product(GRIDS, taus, METHODS))
        probes.extend(Case(model, n, taus[-1], "probe", method)
                      for n, method in product((64, 512), METHODS))
    return startup, main, probes


def read_report(file):
    with file.open(encoding="utf-8-sig") as stream:
        return dict(line.strip().split("=", 1) for line in stream if "=" in line)


def read_step(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return [row for row in csv.DictReader(stream) if row["step"] == "1"]


def close(actual, expected):
    return math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-15)


def check_metadata(case, report):
    main = case.kind != "startup"
    model = case.model
    expected = {"id": case.case_id, "study": "E8", "model": model, "source": "none",
                "initial": "two_mode" if model == "SS" else "pfc_smooth", "order": "2",
                "mode": "window" if main else "evolution", "cold": "true", "steps": "1",
                "repeat": "1", "full_state": "false", "boundary": "periodic",
                "history_step": "2" if main else "1"}
    if main:
        expected.update(method=case.method, restart="false")
    issues = [f"{key}={report.get(key, '<missing>')} (expected {value})"
              for key, value in expected.items() if report.get(key) != value]
    numbers = {"nx": case.size, "ny": case.size, "lx": 2 * math.pi, "ly": 2 * math.pi,
               "rho": 1, "epsilon": 0.03 if model == "SS" else 0.35,
               "mean": 0 if model == "SS" else -0.35, "sigma": 0.125,
               "max_iterations": CAPS[case.kind],
               "start_time": float(case.tau) if main else 0}
    for key, value in numbers.items():
        if not close(float(report.get(key, "nan")), value):
            issues.append(f"{key}={report.get(key, '<missing>')} (expected {value:g})")
    if not math.isclose(float(report["tolerance"]), TOLERANCES[case.kind], rel_tol=1e-12):
        issues.append(f"tolerance={report['tolerance']} (expected {TOLERANCES[case.kind]:g})")
    tau = float(report["final_time"]) / int(report["steps"])
    if not close(tau, float(case.tau)):
        issues.append(f"time step {tau:g} differs from {case.tau}")
    if main:
        replay = PureWindowsPath(report["replay"])
        if replay.parts[-3:] != (case.startup_id, "repeat_1", "replay.bin"):
            issues.append(f"replay does not refer to {case.startup_id}/repeat_1/replay.bin")
    return issues


def residual(row):
    return float(row["R_h"] if "R_h" in row else row["R_J"])


def load_case(case, run_dir):
    row = {"case_id": case.case_id, "model": case.model, "N": case.size, "tau": case.tau,
           "method": case.method, "method_label": METHODS.get(case.method, ""), "status": "missing"}
    report = read_report(run_dir / "results.txt")
    row["report_status"] = report.get("status", "incomplete")
    row["tolerance"] = float(report["tolerance"])
    row["max_iterations"] = int(report["max_iterations"])
    row["source_sha256"] = report.get("source_sha256", "")
    if case.kind == "startup":
        row["method"] = report.get("method", "")
        row["method_label"] = METHODS.get(row["method"], row["method"])
    else:
        row["_replay"] = PureWindowsPath(report["replay"])
    issues = check_metadata(case, report)
    if not row["source_sha256"]:
        issues.append("source fingerprint is missing")
    if case.kind == "startup" and not (run_dir / "replay.bin").is_file():
        issues.append("shared startup replay.bin is missing")

    step_rows = read_step(run_dir / "time_history.csv")
    if len(step_rows) != 1:
        raise ValueError(f"expected one local step-1 summary, found {len(step_rows)}")
    step = step_rows[0]
    time = float(step["time"])
    expected_time = float(case.tau) * (1 if case.kind == "startup" else 2)
    if not close(time, expected_time):
        issues.append(f"step-1 time {time:g} differs from {expected_time:g}")
    row.update(accepted=int(step["accepted"]), iterations=int(step["iterations"]),
               common_iterations=int(step["common_iterations"]), final_R_h=residual(step),
               reconstruction_R_h=float(step.get("reconstruction_R_h", step.get("reconstruction_R_J", "nan"))),
               forward_fft=int(step["forward_fft"]), inverse_fft=int(step["inverse_fft"]),
               common_seconds=float(step["common_seconds"]), solve_seconds=float(step["solve_seconds"]),
               stop_reason=step["stop_reason"])
    row["total_fft"] = row["forward_fft"] + row["inverse_fft"]
    row["threshold_reached"] = int(row["common_iterations"] >= 0)

    samples = read_step(run_dir / "iteration_history.csv")
    sample_iterations = [int(sample["k"]) for sample in samples]
    if not samples or sample_iterations != list(range(row["iterations"] + 1)):
        raise ValueError("iteration_history.csv does not cover every local step-1 iterate from k=0 to termination")
    observed = [residual(sample) for sample in samples]
    finite = [value for value in observed if math.isfinite(value)]
    # Use a fixed-size terminal window. These observations are not an estimate
    # of a precision limit when the solve stops at the prescribed tolerance.
    tail = [value for value in observed[1:][-TAIL_LENGTH:] if math.isfinite(value)]
    row.update(initial_R_h=observed[0], min_R_h=min(finite, default=None),
               history_samples=len(observed), finite_residual_samples=len(finite), tail_samples=len(tail),
               tail_min_R_h=min(tail, default=None), tail_median_R_h=median(tail) if tail else None,
               tail_max_R_h=max(tail, default=None))
    if not math.isclose(row["final_R_h"], observed[-1], rel_tol=1e-12):
        issues.append("terminal residual disagrees with iteration history")
    if len(finite) != len(observed) or any(value < 0 for value in finite):
        issues.append("iteration history contains a nonfinite or negative residual")
    common = row["common_iterations"]
    if 0 <= common <= row["iterations"]:
        row["verified_R_h"] = observed[common]
        if not 0 <= observed[common] <= row["tolerance"]:
            issues.append("common_iterations does not identify a residual at or below tolerance")
    elif common != -1:
        issues.append("common_iterations is out of range")

    if row["accepted"] == 1 and row["report_status"] == "complete":
        row["status"] = "accepted"
        if not row["threshold_reached"] or row["final_R_h"] > row["tolerance"]:
            issues.append("accepted step did not meet the verified residual threshold")
        if case.kind == "startup" and not 0 < row.get("verified_R_h", math.nan) <= row["tolerance"]:
            issues.append("startup has no positive, finite verified threshold residual")
        if not math.isfinite(row["reconstruction_R_h"]):
            issues.append("accepted step has no finite direct reconstruction residual")
    elif row["accepted"] == 0 and row["report_status"] == "failed":
        row["status"] = "iteration_limit" if row["stop_reason"] == "iteration_limit" else "failed"
        if row["status"] == "iteration_limit" and row["iterations"] != row["max_iterations"]:
            issues.append("reported iteration limit does not match the configured cap")
    else:
        row["status"] = "incomplete"
        issues.append(f"report status={row['report_status']}, step accepted={row['accepted']}")
    if issues:
        row["status"] = "invalid" if row["status"] != "incomplete" else row["status"]
        row["issue"] = " | ".join(issues)
    return row


def summarize_case(case, root):
    try:
        return load_case(case, root / case.case_id / "repeat_1")
    except (OSError, KeyError, TypeError, ValueError, ZeroDivisionError, csv.Error) as error:
        return {"case_id": case.case_id, "model": case.model, "N": case.size, "tau": case.tau,
                "method": case.method, "method_label": METHODS.get(case.method, ""),
                "status": "missing" if isinstance(error, FileNotFoundError) else "invalid",
                "issue": str(error)}


def write_csv(file, rows, columns):
    with file.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_table(file, main):
    by_case = {row["case_id"]: row for row in main}
    lines = [r"% First verified residual-threshold iteration for accepted BDF2 solves.",
             r"% A dash indicates a missing, failed, or invalid solve or shared startup.",
             r"\begingroup", r"\small", r"\setlength{\tabcolsep}{3pt}",
             r"\begin{tabular}{@{}llrrrrrr@{}}", r"\hline",
             r"& & & \multicolumn{5}{c}{Grid size $N$} \\",
             r"Model & Method & $\tau$ & 32 & 64 & 128 & 256 & 512 \\",
             r"\hline"]
    for model, taus in TAUS.items():
        for tau, method in product(taus, METHODS):
            row = [model, METHODS[method], tau]
            for n in GRIDS:
                result = by_case[Case(model, n, tau, "main", method).case_id]
                valid = result["status"] == "accepted" and result["startup_status"] == "accepted"
                row.append(str(result["common_iterations"]) if valid else "--")
            lines.append(" & ".join(row) + r" \\")
        lines.append(r"\hline")
    lines.extend((r"\end{tabular}", r"\endgroup"))
    file.write_text("\n".join(lines) + "\n", encoding="utf-8")


def validate_shared_runs(cases, rows, startup):
    groups = {}
    for case, row in zip(cases, rows):
        if "_replay" in row:
            groups.setdefault(case.startup_id, []).append(row)
    for startup_id, group in groups.items():
        issues = []
        if len({row["_replay"] for row in group}) > 1:
            issues.append(f"methods do not share the same {startup_id} replay")
        fingerprints = {row["source_sha256"] for row in group}
        startup_fingerprint = startup[startup_id].get("source_sha256")
        if startup_fingerprint:
            fingerprints.add(startup_fingerprint)
        if len(fingerprints) > 1:
            issues.append("source fingerprints differ between runs using the shared history")
        initial = [row["initial_R_h"] for row in group]
        if max(initial) - min(initial) > 8 * sys.float_info.epsilon:
            issues.append("initial residuals differ by more than roundoff")
        if issues:
            for row in group:
                row["status"] = "invalid"
                row["issue"] = " | ".join(filter(None, [row.get("issue", ""), *issues]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path(__file__).resolve().parents[1] / "results",
                        help="results root containing the E8 directory")
    args = parser.parse_args()
    output = args.results / "E8"
    run_root = output / "runs"
    startup_cases, main_cases, probe_cases = expected_cases()
    all_ids = {case.case_id for case in (*startup_cases, *main_cases, *probe_cases)}
    actual_ids = {path.name for path in run_root.glob("E8_*") if path.is_dir()}
    unexpected = sorted(actual_ids - all_ids)
    startup = {case.case_id: summarize_case(case, run_root) for case in startup_cases}
    main_rows = [summarize_case(case, run_root) for case in main_cases]
    probes = [summarize_case(case, run_root) for case in probe_cases]
    validate_shared_runs(main_cases + probe_cases, main_rows + probes, startup)
    by_probe = {row["case_id"]: row for row in probes}
    for case, row in zip(main_cases, main_rows):
        shared = startup[case.startup_id]
        row.update(startup_case_id=case.startup_id, startup_status=shared["status"],
                   startup_R_h=shared.get("final_R_h"))
        probe = by_probe.get(f"{case.case_id}_probe")
        if probe is not None:
            row.update(probe_status=probe["status"], probe_tail_min_R_h=probe.get("tail_min_R_h"))

    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "E8_summary.csv", main_rows, METRICS + (
        "startup_case_id", "startup_status", "startup_R_h", "probe_status", "probe_tail_min_R_h"))
    write_csv(output / "E8_roundoff.csv", probes, METRICS)
    write_table(output / "E8_iterations.tex", main_rows)

    failed = [row for row in (*startup.values(), *main_rows) if row["status"] != "accepted"]
    probe_statuses = ("accepted", "iteration_limit")
    failed.extend(row for row in probes if row["status"] not in probe_statuses)
    print(f"E8 startup {sum(row['status'] == 'accepted' for row in startup.values())}/{len(startup)} accepted, "
          f"main {sum(row['status'] == 'accepted' for row in main_rows)}/{len(main_rows)} accepted, "
          f"probes {sum(row['status'] in probe_statuses for row in probes)}/{len(probes)} recorded.")
    print(f"Wrote E8_summary.csv, E8_roundoff.csv and E8_iterations.tex to {output}.")
    for row in failed[:10]:
        print(f"{row['case_id']}: {row['status']} {row.get('issue', row.get('stop_reason', ''))}", file=sys.stderr)
    if len(failed) > 10:
        print(f"{len(failed) - 10} additional missing, failed, or invalid cases.", file=sys.stderr)
    if unexpected:
        print(f"Unexpected E8 directories: {', '.join(unexpected)}", file=sys.stderr)
    return 1 if failed or unexpected else 0


if __name__ == "__main__":
    raise SystemExit(main())
