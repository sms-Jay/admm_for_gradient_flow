"""Run the E9/E10 opt-in studies from the existing experiment manifest."""

import argparse
import csv
from copy import deepcopy
from hashlib import sha256
import json
import math
from pathlib import Path
import statistics
import struct
import subprocess
import sys
import time


EXPERIMENT = Path(__file__).resolve().parents[1]
ARCHIVE = EXPERIMENT.parent / "paper_sinum" / "reproducibility" / "e8" / "experiment" / "results"
GROUPS = json.loads((EXPERIMENT / "configs" / "solver_studies.json").read_text(encoding="utf-8"))


def read_csv(path):
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def report(path):
    if not path.is_file():
        return {}
    return dict(line.split("=", 1) for line in path.read_text(encoding="utf-8").splitlines()
                if "=" in line)


def fingerprint(path):
    with path.open("rb") as stream:
        return sha256(stream.read()).hexdigest()


def number(value):
    return str(value).lower() if isinstance(value, bool) else str(value)


def cxx_arguments(case, destination):
    args = []
    for key, value in case.items():
        if key != "priority" and value != "":
            args.extend((f"--{key}", number(value)))
    return args + ["--output", str(destination)]


def matching_stamp(saved, current, study):
    if saved == current:
        return True
    # The read-only NSS observer is disabled in legacy E9/E10. Use the
    # project's compatibility registry only there, never for new studies.
    if study not in ('E9', 'E10'):
        return False
    registry = EXPERIMENT / 'source_fingerprint_aliases.json'
    aliases = {p['source_sha256']: p['compatible_sha256']
               for p in json.loads(registry.read_text(encoding='utf-8'))}

    def canonical(stamp):
        source = stamp.get('source_sha256')
        return dict(stamp, source_sha256=aliases.get(source, source))

    return canonical(saved) == canonical(current)


def run(case, dest, executable):
    command = [str(executable), *cxx_arguments(case, dest)]
    # A replay is an input, as important as the case flags when deciding reuse.
    replay_hash = fingerprint(Path(case["replay"])) if case.get("replay") else ""
    stamp = {"arguments": command[1:], "source_sha256": (executable.parent / "source.sha256")
             .read_text(encoding="ascii").strip(), "replay_sha256": replay_hash}
    if dest.exists():
        saved_config = dest / "command.json"
        if not saved_config.is_file() or not matching_stamp(
                json.loads(saved_config.read_text()), stamp, case.get('study')):
            print(f"Preserved existing output with different inputs: {dest}", flush=True)
            return "configuration_mismatch"
        saved = report(dest / "results.txt")
        outcome = saved.get("status", "")
        if outcome in ("complete", "failed"):
            print(f"{dest.parent.name}/{dest.name}: reused ({outcome})", flush=True)
            return outcome
        print(f"Preserved incomplete output: {dest}", flush=True)
        return "incomplete"

    dest.mkdir(parents=True)
    saved_config = dest / "command.json"
    saved_config.write_text(json.dumps(stamp, indent=2) + "\n", encoding="utf-8")
    (dest / "invocation.json").write_text(json.dumps(command, indent=2) + "\n", encoding="utf-8")
    print(f"Running {dest.parent.name}/{dest.name}", flush=True)
    started = time.perf_counter()
    with (dest / "console.log").open("w", encoding="utf-8") as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    seconds = time.perf_counter() - started
    outcome = report(dest / "results.txt").get("status", "")
    (dest / "process.json").write_text(json.dumps({"exit_code": result.returncode,
                                                   "wall_seconds": seconds,
                                                   "status": outcome}, indent=2) + "\n",
                                       encoding="utf-8")
    print(f"{dest.parent.name}/{dest.name}: {outcome or 'failed'} ({seconds:.1f} s)", flush=True)
    return outcome or "process_failure"


def compatible_replay(file, case, step, when):
    if not file.is_file():
        return False
    models = {"SS": 0, "NSS": 1, "PFC": 2}
    nx, ny = case["nx"], case["ny"]
    words = ("lx", "ly", "epsilon", "beta", "sigma", "mobility")
    with file.open("rb") as stream:
        header = stream.read(79)
        if len(header) != 79:
            return False
        magic, gx, gy, model, order, lx, ly, tau, epsilon, beta, sigma, mobility = struct.unpack(
            "<7s4i7d", header)
        if (magic, gx, gy, model, order) != (b"PFRPLY2", nx, ny, models[case["model"]], case["order"]):
            return False
        if tau != case["final_time"] / case["steps"] or any(
                not math.isclose(v, case[k], rel_tol=1e-14)
                for k, v in zip(words, (lx, ly, epsilon, beta, sigma, mobility))):
            return False
        while header := stream.read(12):
            if len(header) != 12:
                return False
            saved_step, saved_time = struct.unpack("<id", header)
            end = stream.tell() + 24 * nx * ny
            if end > file.stat().st_size:
                return False
            if saved_step == step and math.isclose(saved_time, when, rel_tol=1e-14):
                return True
            stream.seek(end)
    return False


def e9_configurations(manifest, smoke, phase):
    config = GROUPS["E9"]
    grids = config["grids"]
    if smoke:
        grids = [config["smoke_grid"]]
    elif phase == "pilot":
        grids = [config["pilot_grid"]]
    for model, template in config["case_templates"].items():
        for grid in grids:
            if smoke:
                example = manifest[template.format(grid=config["grids"][0])]
                startup = deepcopy(manifest[example["replay"]])
                startup.update(id=f"E9_{model}_N{grid:04d}_BE", study="E9",
                               nx=grid, ny=grid, threads=2)
            else:
                example = manifest[template.format(grid=grid)]
                startup = deepcopy(manifest[example["replay"]])
            for method in config["methods"]:
                case = deepcopy(example)
                case.update(id=f"E9_{model}_N{grid:04d}_{method}", study="E9",
                            role="absolute_residual_bdf2", method=method, nx=grid, ny=grid,
                            threads=startup["threads"], absolute_tolerance=config["absolute_tolerance"],
                            notes="absolute_grid_residual__shared_e8_BE_history")
                yield case, startup


def e9_history(startup, directory, root, executable, smoke):
    id_ = startup["id"]
    # The evolution driver appends the accepted BE field and its predecessor
    # as the history record for the next (BDF2) time step.
    when = 2 * startup["final_time"]
    local = directory / "histories" / id_ / "repeat_1"
    paths = [local]
    if not smoke:
        paths = [source / "E8" / "runs" / id_ / "repeat_1"
                 for source in (root, EXPERIMENT / "results", ARCHIVE)] + paths
    for folder in paths:
        file = folder / "replay.bin"
        if compatible_replay(file, startup, 2, when):
            return file
    if run(startup, local, executable) != "complete":
        raise RuntimeError(f"Cannot create the shared BE history in {local}")
    file = local / "replay.bin"
    if not compatible_replay(file, startup, 2, when):
        raise RuntimeError(f"Unexpected shared BE replay contents in {file}")
    return file


def e9_measurement(case, dest, state):
    rows = read_csv(dest / "absolute_summary.csv")
    last = rows[-1] if rows else {}
    return {
        "case_id": case["id"], "model": case["model"], "method": case["method"],
        "N": case["nx"], "tau": case["final_time"], "tol_abs": case["absolute_tolerance"],
        "status": state, "accepted": last.get("accepted", "0"),
        "first_below_tolerance": last.get("first_below_tolerance", ""),
        "final_k": last.get("final_k", ""), "maintained_residual": last.get("maintained_residual", ""),
        "grid_residual": last.get("grid_residual", ""),
        "solver_forward_fft": last.get("solver_forward_fft", ""),
        "solver_inverse_fft": last.get("solver_inverse_fft", ""),
        "verification_forward_fft": last.get("verification_forward_fft", ""),
        "verification_inverse_fft": last.get("verification_inverse_fft", ""),
        "verification_seconds": last.get("verification_seconds", ""),
        "stop_reason": last.get("stop_reason", state), "run_directory": str(dest)
    }


def e9(manifest, directory, root, executable, smoke, phase, run_id):
    if phase == "all" and not smoke:
        if not e9(manifest, directory, root, executable, False, "pilot", ""):
            print("E9 pilot failed. The fixed threshold has not been changed.", flush=True)
            return False
    container = "pilot" if phase == "pilot" else "runs"
    summary = "E9_pilot.csv" if phase == "pilot" else "E9_summary.csv"
    config = list(e9_configurations(manifest, smoke, phase))
    result = []
    for case, startup in config:
        dest = directory / container / case["id"] / "repeat_1"
        if phase != "summarize" and (not run_id or case["id"] == run_id):
            case["replay"] = str(e9_history(startup, directory, root, executable, smoke))
            state = run(case, dest, executable)
        else:
            state = report(dest / "results.txt").get("status", "missing")
        result.append(e9_measurement(case, dest, state))
        write_csv(directory / summary, result)
    return all(row["accepted"] == "1" for row in result if not run_id or row["case_id"] == run_id)


def e10_configurations(manifest, smoke):
    config = GROUPS["E10"]
    for model, case_template in config["case_templates"].items():
        original = manifest[case_template]
        for strategy, values in config["strategies"].items():
            case = deepcopy(original)
            case.update(values)
            case.update(id=f"E10_{model}_{strategy}", study="E10", role="relaxation_trajectory",
                        sweep_diagnostics=True, notes="same_table2_setup__relaxation_ablation")
            if smoke:
                steps = config["smoke_steps"]
                nx, ny = config["smoke_grids"][model]
                case.update(nx=nx, ny=ny, steps=steps,
                            final_time=original["final_time"] / original["steps"] * steps,
                            threads=2, history_step=steps, repeat=1,
                            snapshots="0", replay_times="")
            yield model, strategy, case


def trajectory_case(case, strategy, repeat, paired_steps):
    case = deepcopy(case)
    if strategy == "A10" and repeat == 1:
        tau = case["final_time"] / case["steps"]
        case["replay_times"] = ",".join(str(step*tau) for step in paired_steps)
    return case


def e10_measurement(model, strategy, repeat, case, dest, state, paired_step=""):
    step_rows = read_csv(dest / "time_history.csv")
    sweep_rows = read_csv(dest / "iteration_history.csv")
    complete = (state == "complete" and len(step_rows) == case["steps"] and
                all(row["accepted"] == "1" for row in step_rows))
    cpu_times = [row.get("solve_cpu_seconds", "") for row in step_rows]
    per_step = lambda key: sum(int(row[key]) for row in step_rows)
    per_sweep = lambda key: sum(int(row[key]) for row in sweep_rows)
    return {
        "model": model, "strategy": strategy, "method": case["method"], "repeat": repeat,
        "paired_step": paired_step, "status": "complete" if complete else
        ("inconsistent_output" if state == "complete" else state),
        "accepted_steps": sum(row["accepted"] == "1" for row in step_rows),
        "stop_reason": step_rows[-1]["stop_reason"] if step_rows else state,
        "iterations": per_step("iterations") if step_rows else "",
        "fft": per_step("forward_fft") + per_step("inverse_fft") if step_rows else "",
        "solve_seconds": sum(float(row["solve_seconds"]) for row in step_rows) if step_rows else "",
        "solve_cpu_seconds": sum(map(float, cpu_times)) if cpu_times and all(cpu_times) else "",
        "final_R_h": step_rows[-1]["R_h"] if step_rows else "",
        "final_residual_l2": sweep_rows[-1]["residual_l2"] if sweep_rows else "",
        "objective_evaluations": per_sweep("objective_evaluations") if sweep_rows else "",
        "derivative_evaluations": per_sweep("derivative_evaluations") if sweep_rows else "",
        "initial_unit_steps": sum(row["alpha_source"] == "initial" for row in sweep_rows),
        "search_fallbacks": sum(row["alpha_source"] == "search_fallback" for row in sweep_rows),
        "search_upper_hits": per_sweep("search_upper_hit") if sweep_rows else "",
        "ordinary_corrections": per_step("ordinary_corrections") if step_rows else "",
        "threads": case["threads"], "run_directory": str(dest)
    }


def e10_aggregate(raw, cases, repeats):
    summary = []
    for model, strategy, case in cases:
        group = [row for row in raw if (row["model"], row["strategy"], row["status"]) ==
                 (model, strategy, "complete")]
        entry = {"model": model, "strategy": strategy, "method": case["method"], "threads": case["threads"],
                 "steps": case["steps"], "completed_repeats": len(group), "expected_repeats": repeats}
        for metric in ("iterations", "fft", "solve_seconds", "solve_cpu_seconds", "objective_evaluations",
                       "search_fallbacks", "search_upper_hits"):
            values = [row[metric] for row in group]
            available = bool(values) and all(value != "" for value in values)
            entry.update({f"{metric}_median": statistics.median(values) if available else "",
                          f"{metric}_min": min(values) if available else "",
                          f"{metric}_max": max(values) if available else ""})
        summary.append(entry)
    return summary


def e10_search_comparisons(costs):
    result = []
    lookup = {(row["model"], row["strategy"]): row for row in costs}
    for model in GROUPS["E10"]["case_templates"]:
        search = lookup[model, "SEARCH"]
        for strategy in ("A15", "A18"):
            fixed = lookup[model, strategy]
            complete = all(row["completed_repeats"] == row["expected_repeats"] for row in (search, fixed))
            record = {"model": model, "fixed_strategy": strategy,
                      "status": "complete" if complete else "pending_repeats"}
            for key in ("iterations", "fft", "solve_seconds", "solve_cpu_seconds"):
                field = f"{key}_median"
                available = complete and all(row[field] != "" for row in (search, fixed))
                avoided = fixed[field] - search[field] if available else ""
                record[f"saved_{key}"] = avoided
                record[f"saved_{key}_percent"] = 100 * avoided / fixed[field] if available and fixed[field] else ""
            result.append(record)
    return result


def e10(manifest, directory, executable, smoke, phase, run_id):
    config = GROUPS["E10"]
    repeats = 1 if smoke else config["repeats"]
    paired_steps = [2, 3] if smoke else config["paired_steps"]
    cases = list(e10_configurations(manifest, smoke))
    methods = list(config["strategies"])
    all_rows = []
    for repeat in range(1, repeats + 1):
        for index, model in enumerate(config["case_templates"]):
            offset = (index + repeat - 1) % len(methods)
            order = methods[offset:] + methods[:offset]
            for strategy in order:
                case = next(case for m, s, case in cases if m == model and s == strategy)
                trial = trajectory_case(case, strategy, repeat, paired_steps)
                dest = directory / "runs" / trial["id"] / f"repeat_{repeat}"
                if phase in ("all", "formal") and (not run_id or trial["id"] == run_id):
                    state = run(trial, dest, executable)
                else:
                    state = report(dest / "results.txt").get("status", "missing")
                all_rows.append(e10_measurement(model, strategy, repeat, trial, dest, state))
                write_csv(directory / "E10_raw.csv", all_rows)
                costs = e10_aggregate(all_rows, cases, repeats)
                write_csv(directory / "E10_cost.csv", costs)
                write_csv(directory / "E10_search_comparison.csv", e10_search_comparisons(costs))
    if phase in ("all", "paired", "summarize") and not run_id:
        paired = []
        for model, strategy, initial in cases:
            ref = directory / "runs" / f"E10_{model}_A10" / "repeat_1" / "replay.bin"
            for step in paired_steps:
                tau = initial["final_time"] / initial["steps"]
                case = {**initial, "id": f"E10_{model}_step{step:03d}_{strategy}",
                        "role": "paired_relaxation", "mode": "replay", "steps": 1,
                        "final_time": tau, "cold": True, "history_step": step, "replay": str(ref),
                        "replay_times": "", "snapshots": "0", "repeat": 1,
                        "notes": "A10_reference__same_frozen_history_and_zero_multiplier"}
                dest = directory / "paired" / case["id"] / "repeat_1"
                if phase != "summarize" and compatible_replay(ref, case, step, step*tau):
                    state = run(case, dest, executable)
                else:
                    state = report(dest / "results.txt").get("status", "missing_reference")
                paired.append(e10_measurement(model, strategy, 1, case, dest, state, step))
                write_csv(directory / "E10_paired.csv", paired)
        if not all(row["status"] == "complete" for row in paired) and phase == "paired":
            return False
        if not all(row["status"] == "complete" for row in paired) and phase == "all":
            return False
    if phase == "paired":
        return True
    return all(row["status"] == "complete" for row in all_rows
               if not run_id or Path(row["run_directory"]).parent.name == run_id)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment", choices=("E9", "E10"))
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--executable", type=Path)
    parser.add_argument("--phase", choices=("all", "pilot", "formal", "paired", "summarize"), default="all")
    parser.add_argument("--run-id", default="")
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    if (args.experiment, args.phase) in (("E9", "paired"), ("E10", "pilot")):
        parser.error("Pilot is for E9; paired is for E10.")
    manifest = {case["id"]: case for case in json.load(sys.stdin)}
    if args.experiment == "E9":
        plan = [case for case, _ in e9_configurations(manifest, args.smoke, args.phase)]
    else:
        plan = [case for _, _, case in e10_configurations(manifest, args.smoke)]
    chosen = [case for case in plan if not args.run_id or case["id"] == args.run_id]
    if not chosen:
        parser.error("No matching case.")
    if args.list:
        for case in chosen:
            print(f"{case['id']:<26} {case['nx']}x{case['ny']}  tau={case['final_time']/case['steps']:g}"
                  f"  steps={case['steps']}  repeat={case['repeat']}")
        return 0
    if args.phase != "summarize" and (not args.executable or not args.executable.is_file()):
        parser.error("A built phase_experiment executable is required.")
    root = args.results.resolve()
    directory = root / args.experiment
    directory.mkdir(parents=True, exist_ok=True)
    if args.experiment == "E9":
        success = e9(manifest, directory, root, args.executable, args.smoke, args.phase, args.run_id)
    else:
        success = e10(manifest, directory, args.executable, args.smoke, args.phase, args.run_id)
    return 0 if success else 2


if __name__ == "__main__":
    sys.exit(main())
