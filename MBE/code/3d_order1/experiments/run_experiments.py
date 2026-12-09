"""Run C++ 3D experiments and incrementally pack one MATLAB data bundle.

Python schedules runs, creates reproducible random input and exports data.
All PDE solves are performed by mbe3d; all figures and regressions use MATLAB.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys

import numpy as np
from scipy.io import loadmat, savemat

from manifest import build_manifest, build_selection


CODE = Path(__file__).resolve().parents[1]
MODEL_DIRECTORY = CODE.parents[1]
BUILD_DIRECTORY = MODEL_DIRECTORY / "build" / CODE.name
DOC_DIRECTORY = MODEL_DIRECTORY / "doc" / CODE.name
INDEX_FIELDS = ("run_id", "model", "case_id", "study_id", "category", "method", "status",
                "Nx", "Ny", "Nz", "Lx", "Ly", "Lz", "epsilon", "mobility", "dt", "tau",
                "T", "rho", "beta", "num_threads", "cpu_seconds", "completed_T", "message")
STRING_FIELDS = {"run_id", "model", "case_id", "study_id", "category", "method", "status", "message"}


def json_text(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def read_json(path, default=None):
    if not path.is_file():
        return {} if default is None else default
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False), encoding="utf-8")
    temporary.replace(path)


def items(value):
    if isinstance(value, dict):
        return [value]
    return [item for item in np.atleast_1d(value).reshape(-1) if isinstance(item, dict)]


def rows(table):
    if not isinstance(table, dict) or not table:
        return []
    columns = {name: np.atleast_1d(value).reshape(-1) for name, value in table.items()}
    sizes = {value.size for value in columns.values()}
    if len(sizes) != 1:
        raise ValueError("Inconsistent column lengths in the existing MAT index.")
    return [dict(zip(columns, values)) for values in zip(*columns.values())]


def index_row(run, summary=None):
    p = run["parameters"]
    s = summary or {}
    return dict(run_id=run["run_id"], model=run["model"], case_id=run["model"],
                study_id=run["study_id"], category=run["category"], method=p["method"],
                status=s.get("status", "not_run"),
                **{key: p[key] for key in ("Nx", "Ny", "Nz", "Lx", "Ly", "Lz", "epsilon",
                                          "mobility", "T", "rho", "beta", "num_threads")},
                dt=p["tau"], tau=p["tau"], cpu_seconds=s.get("cpu_seconds", math.nan),
                completed_T=s.get("last_accepted_time", 0), message=s.get("message", "Not run."))


def column_table(records):
    return {name: np.asarray([record.get(name, "" if name in STRING_FIELDS else math.nan)
                             for record in records], dtype=object if name in STRING_FIELDS else float)
                 .reshape(-1, 1) for name in INDEX_FIELDS}


def object_array(records):
    result = np.empty((1, len(records)), dtype=object)
    for index, record in enumerate(records):
        result[0, index] = record
    return result


def numeric_csv(path):
    if not path.is_file():
        return {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader([stream.readline()]), [])
        first = stream.readline()
        if not first:
            return {}
        content = [first, *stream]
    values = np.loadtxt(content, delimiter=",", ndmin=2)
    if values.shape[1] != len(header):
        raise ValueError(f"Invalid numeric column count: {path}")
    return {name: values[:, index:index + 1] for index, name in enumerate(header)}


def read_fields(path, p, completed):
    nx, ny, nz = (int(p[key]) for key in ("Nx", "Ny", "Nz"))
    count = nx * ny * nz
    shape = (ny, nx, nz, 0)
    output = {name: np.empty(shape) for name in ("U", "DeltaU", "energy_density", "slope_sq")}
    if not path.is_file():
        if completed:
            raise ValueError(f"Completed run has no field file: {path}")
        return np.empty(0), output
    with path.open("rb") as stream:
        header = stream.read(20)
        if len(header) != 20 or header[:8] != b"MBE3DF1\0":
            raise ValueError(f"Invalid 3D field header: {path}")
        if struct.unpack("<III", header[8:]) != (nx, ny, nz):
            raise ValueError(f"Field dimensions differ from the saved parameters: {path}")
        payload = np.fromfile(stream, dtype="<f8")
    stride = 1 + 4 * count
    if payload.size % stride and completed:
        raise ValueError(f"Truncated completed field record: {path}")
    payload = payload[:payload.size // stride * stride].reshape(-1, stride)
    times = payload[:, 0].copy()
    if np.any(~np.isfinite(payload)) or np.any(np.diff(times) <= 0):
        raise ValueError(f"Invalid 3D snapshot values/times: {path}")
    for component, name in enumerate(output):
        values = payload[:, 1 + component * count:1 + (component + 1) * count]
        output[name] = values.reshape(-1, nx, ny, nz).transpose(2, 1, 3, 0).copy()
    if completed and (not times.size or abs(times[-1] - p["T"]) > 1e-11 * max(1, p["T"])):
        raise ValueError(f"Completed field file does not reach T: {path}")
    return times, output


def parse_record(directory, run, config, summary):
    p = run["parameters"]
    completed = summary.get("status") == "completed"
    times, fields = read_fields(directory / "fields.bin", p, completed)
    coordinates = {axis: (np.arange(p[size]) + 0.5) * p[length] / p[size]
                   for axis, size, length in (("x", "Nx", "Lx"), ("y", "Ny", "Ly"),
                                              ("z", "Nz", "Lz"))}
    initial = fields["U"][:, :, :, 0].copy() if times.size and times[0] == 0 else np.empty(0)
    return dict(run_id=run["run_id"], config_json=json_text(config),
                summary_json=json_text(summary), **coordinates, snapshot_times=times,
                **fields, initial_condition=dict(U0=initial),
                diagnostics=numeric_csv(directory / "diagnostics.csv"),
                inner_history=numeric_csv(directory / "inner_history.csv"))


def load_bundle(path, smoke):
    if not path.is_file():
        return {}, {}, [], {}
    data = loadmat(path, simplify_cells=True)
    if int(data.get("format_version", 0)) != 3:
        raise ValueError("This result directory does not contain a format-3 3D bundle.")
    metadata = json.loads(str(data.get("metadata_json", "{}")))
    if bool(metadata.get("is_smoke", False)) != smoke:
        raise ValueError("Smoke and formal results must use different result directories.")
    records = {str(record["run_id"]): record for record in items(data.get("runs", []))}
    index = {str(record["run_id"]): record for record in rows(data.get("run_index", {}))}
    return records, index, items(data.get("random_inputs", [])), metadata


def pack_bundle(path, records, index, random_inputs, selection, metadata):
    payload = dict(format_version=3, run_index=column_table(list(index.values())),
                   runs=object_array(list(records.values())), random_inputs=object_array(random_inputs),
                   selection_json=json_text(selection), metadata_json=json_text(metadata))
    temporary = path.with_name(path.name + ".tmp")
    savemat(temporary, payload, appendmat=False, do_compression=True, long_field_names=True)
    check = loadmat(temporary, simplify_cells=True, variable_names=["format_version", "run_index"])
    if int(check["format_version"]) != 3 or len(rows(check["run_index"])) != len(index):
        raise RuntimeError("MAT validation failed; the previous data.mat was preserved.")
    temporary.replace(path)


def trilinear_cell_centers(base, sizes):
    result = base
    for axis, count in enumerate(sizes):
        current = result.shape[axis]
        if current == count:
            continue
        coordinates = (np.arange(count) + 0.5) * (current / count) - 0.5
        lower = np.floor(coordinates).astype(np.int64)
        fraction = coordinates - lower
        shape = [1, 1, 1]
        shape[axis] = count
        fraction = fraction.reshape(shape)
        result = (1 - fraction) * np.take(result, lower % current, axis=axis) + \
                 fraction * np.take(result, (lower + 1) % current, axis=axis)
    return result


def random_input(work, p, random_inputs):
    if p["initial_condition"] != "uniform_random":
        return None, None
    directory = work / "inputs"
    directory.mkdir(exist_ok=True)
    tag = f"PCG64_base_N128_seed{p['seed']}_a{p['random_amplitude']:.10g}"
    saved = next((item for item in random_inputs if str(item.get("name")) == tag), None)
    base_file = directory / (tag + ".npy")
    if saved is not None:
        base = np.asarray(saved["values"], dtype=np.float64)
    elif base_file.is_file():
        base = np.load(base_file, allow_pickle=False)
    else:
        generator = np.random.Generator(np.random.PCG64(p["seed"]))
        base = generator.uniform(-p["random_amplitude"], p["random_amplitude"], (128, 128, 128))
        np.save(base_file, base, allow_pickle=False)
    if base.shape != (128, 128, 128) or not np.all(np.isfinite(base)):
        raise ValueError("Invalid saved 128-cubed random base field.")
    if saved is None:
        random_inputs.append(dict(name=tag, generator="numpy.random.PCG64", seed=p["seed"],
                                  amplitude=p["random_amplitude"], values=base,
                                  storage="x-major, z-fast", mean=float(np.mean(base))))
    field = trilinear_cell_centers(base, (p["Nx"], p["Ny"], p["Nz"]))
    path = directory / f"{tag}_{p['Nx']}x{p['Ny']}x{p['Nz']}.bin"
    expected_bytes = np.asarray(field, dtype="<f8").tobytes()
    expected_digest = hashlib.sha256(expected_bytes).hexdigest()
    if not path.is_file():
        path.write_bytes(expected_bytes)
    digest = hashlib.file_digest(path.open("rb"), "sha256").hexdigest()
    if digest != expected_digest:
        raise ValueError(f"Saved random input differs from the common base field: {path}")
    return path.resolve(), digest


def config_text(run, initial_file):
    values = dict(run["parameters"], run_id=run["run_id"], study_id=run["study_id"])
    if initial_file is not None:
        values["initial_file"] = str(initial_file)
    lines = []
    for key, value in values.items():
        if isinstance(value, bool):
            value = "true" if value else "false"
        elif isinstance(value, float):
            value = format(value, ".17g")
        lines.append(f"{key}={value}")
    return "\n".join(lines) + "\n"


def same_parameters(old, requested):
    return old == requested


def run_one(work, run, executable, records, index, random_inputs, resume):
    run_id, p = run["run_id"], run["parameters"]
    old = records.get(run_id)
    if old is not None:
        config = json.loads(str(old["config_json"]))
        if not same_parameters(config["parameters"], p):
            raise ValueError(f"Executed parameters changed for {run_id}; use a separate results directory.")
        if json.loads(str(old["summary_json"])).get("status") == "completed":
            print(f"Reusing {run_id}.", flush=True)
            return False
    directory = work / "runs" / run_id
    directory.mkdir(parents=True, exist_ok=True)
    config_path = directory / "config.json"
    previous = read_json(config_path)
    if previous and not same_parameters(previous.get("parameters"), p):
        raise ValueError(f"An unfinished configuration differs from {run_id}; preserved its workspace.")
    initial_file, initial_sha = random_input(work, p, random_inputs)
    config = dict(run_id=run_id, model=run["model"], category=run["category"],
                  study_id=run["study_id"], parameters=p,
                  executable_sha256=hashlib.file_digest(executable.open("rb"), "sha256").hexdigest(),
                  random_transfer="periodic_trilinear_cell_centers" if initial_file else "none")
    if initial_file:
        config.update(initial_file=str(initial_file), initial_sha256=initial_sha,
                      random_base_n=128, random_generator="numpy.random.PCG64")
    cfg = directory / "input.cfg"
    summary_path = directory / "summary.json"
    recovered = read_json(summary_path)
    if recovered.get("status") == "completed" and (directory / "fields.bin").is_file():
        record = parse_record(directory, run, previous or config, recovered)
        records[run_id], index[run_id] = record, index_row(run, recovered)
        print(f"Recovered completed {run_id} from its workspace.", flush=True)
        return True
    checkpoints = any((directory / f"checkpoint_{slot}.bin").is_file() for slot in (0, 1))
    if checkpoints and not resume:
        raise ValueError(f"{run_id} has a checkpoint; pass --resume to continue it.")
    if checkpoints and previous.get("executable_sha256") != config["executable_sha256"]:
        raise ValueError(f"Executable changed during {run_id}; preserved its checkpoint.")
    if checkpoints and previous.get("initial_sha256") != config.get("initial_sha256"):
        raise ValueError(f"Initial input changed during {run_id}; preserved its checkpoint.")
    generated = [directory / name for name in ("diagnostics.csv", "inner_history.csv", "fields.bin",
                                               "config_used.cfg", "summary.json", "solver.log")]
    if not checkpoints and any(path.exists() for path in generated):
        if not resume:
            raise ValueError(f"{run_id} has unfinished output; pass --resume to restart it.")
        if not previous or previous.get("run_id") != run_id \
                or not (work / ".mbe3d_work").is_file() \
                or directory.resolve() != work.resolve() / "runs" / run_id \
                or any(path.is_symlink() or (path.exists() and not path.is_file()) for path in generated):
            raise ValueError(f"Refusing to replace unowned output for {run_id}.")
        # No accepted state was checkpointed. Restart from the same initial field,
        # removing only the known generated files in this owned run directory.
        for path in generated:
            path.unlink(missing_ok=True)
        print(f"Restarting {run_id} from its initial field; no checkpoint was written.", flush=True)
    write_json(config_path, config)
    cfg.write_text(config_text(run, initial_file), encoding="utf-8")
    command = [str(executable), "--config", str(cfg), "--run-directory", str(directory)]
    if checkpoints:
        command.append("--resume")
    before_summary = summary_path.stat().st_mtime_ns if summary_path.is_file() else None
    print(f"Running {run_id}: {p['Nx']}x{p['Ny']}x{p['Nz']}, tau={p['tau']:g}, T={p['T']:g}", flush=True)
    process = subprocess.run(command, capture_output=True, text=True, errors="replace", check=False)
    log = process.stdout + process.stderr
    (directory / "solver.log").write_text(log, encoding="utf-8")
    if log.strip():
        print(log.strip(), flush=True)
    fresh = summary_path.is_file() and summary_path.stat().st_mtime_ns != before_summary
    summary = read_json(summary_path) if fresh else dict(
        run_id=run_id, status="failed", message=log.strip()[-2000:] or "C++ returned without a summary.")
    if process.returncode != 0:
        summary["status"] = "failed"
    if summary.get("status") not in ("completed", "failed", "roundoff_limited"):
        summary["status"] = "failed"
    records[run_id] = parse_record(directory, run, config, summary)
    index[run_id] = index_row(run, summary)
    print(f"{run_id}: {summary['status']}; accepted {summary.get('accepted_steps', 0)} steps.", flush=True)
    return True


def cleanup_workspace(work, final_root):
    if not work.exists():
        return
    if work.is_symlink() or work.resolve() != final_root.resolve() / ".work" \
            or not (work / ".mbe3d_work").is_file():
        raise ValueError("Refusing to clean an unowned workspace.")
    if any(path.is_symlink() for path in work.rglob("*")):
        raise ValueError("Refusing to clean a workspace containing symbolic links.")
    for directory in (work / "runs").glob("*"):
        if any((directory / f"checkpoint_{slot}.bin").is_file() for slot in (0, 1)) \
                and read_json(directory / "summary.json").get("status") != "completed":
            print("Recoverable checkpoints remain in .work.", flush=True)
            return
    shutil.rmtree(work)


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--run", action="store_true")
    action.add_argument("--prepare", action="store_true")
    action.add_argument("--list", action="store_true")
    parser.add_argument("--model", choices=("all", "SS", "NSS"), default="all")
    parser.add_argument("--category", choices=("all", "accuracy", "coarsening", "efficiency"), default="all")
    parser.add_argument("--run-id", action="append", default=[])
    parser.add_argument("--smoke", action="store_true", help="Six short validation runs, stored separately.")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--results", type=Path)
    parser.add_argument("--executable", type=Path,
                        default=BUILD_DIRECTORY / ("mbe3d.exe" if os.name == "nt" else "mbe3d"))
    return parser.parse_args()


def main():
    args = parse_arguments()
    if args.threads < 1:
        raise ValueError("threads must be a positive upper bound.")
    final_root = (args.results or (DOC_DIRECTORY / "checks" / "smoke" if args.smoke else DOC_DIRECTORY / "results")).resolve()
    if args.smoke and final_root == (DOC_DIRECTORY / "results").resolve():
        raise ValueError("Smoke results must not replace the formal results directory.")
    manifest = build_manifest(args.smoke)
    for run in manifest:
        run["parameters"]["num_threads"] = args.threads
    lookup = {run["run_id"]: run for run in manifest}
    if set(args.run_id) - lookup.keys():
        raise ValueError("Unknown run IDs: " + ", ".join(sorted(set(args.run_id) - lookup.keys())))
    selected = [run for run in manifest if (args.model in ("all", run["model"]))
                and (args.category in ("all", run["category"]))
                and (not args.run_id or run["run_id"] in args.run_id)]
    if not selected:
        raise ValueError("No experiment matches the requested selection.")
    if args.list:
        for run in selected:
            p = run["parameters"]
            print(f"{run['run_id']:40s} {run['category']:12s} N={p['Nx']:<3d} tau={p['tau']:<10g} T={p['T']:g}")
        return 0
    final_root.mkdir(parents=True, exist_ok=True)
    work = final_root / ".work"
    if work.exists() and (work.is_symlink() or not (work / ".mbe3d_work").is_file()):
        raise ValueError("The existing .work directory does not belong to this 3D runner.")
    work.mkdir(exist_ok=True)
    (work / ".mbe3d_work").write_text("Generated 3D MBE workspace.\n", encoding="utf-8")
    (work / "inputs").mkdir(exist_ok=True)
    records, index, random_inputs, metadata = load_bundle(final_root / "data.mat", args.smoke)
    previous_index_size = len(index)
    for run in manifest:
        index.setdefault(run["run_id"], index_row(run))
    if not args.run:
        for run in selected:
            directory = work / "runs" / run["run_id"]
            directory.mkdir(parents=True, exist_ok=True)
            (directory / "input.cfg").write_text(config_text(run, None), encoding="utf-8")
        print(f"Prepared {len(selected)} configurations in {work}; no numerical solve was run.")
        return 0
    executable = args.executable.resolve()
    if not executable.is_file():
        raise FileNotFoundError(f"Build the C++ executable first: {executable}")
    for run in selected:
        old = records.get(run["run_id"])
        if old is not None and not same_parameters(json.loads(str(old["config_json"]))["parameters"],
                                                   run["parameters"]):
            raise ValueError(f"Executed parameters changed for {run['run_id']}; use a separate results directory.")
    metadata.update(format="mbe3d_compact", is_smoke=args.smoke,
                    updated_at_utc=datetime.now(timezone.utc).isoformat(),
                    timing_convention="cpu_seconds is elapsed wall time, not process CPU time",
                    storage="U[Ny,Nx,Nz,Ns]; input binary is x-major with z contiguous",
                    declared_manifest=manifest)
    changed = len(index) != previous_index_size or not (final_root / "data.mat").is_file()
    try:
        for run in selected:
            changed = run_one(work, run, executable, records, index, random_inputs, args.resume) or changed
            write_json(work / "progress.json", dict(
                last_run=run["run_id"], status=index[run["run_id"]]["status"],
                completed=sum(row["status"] == "completed" for row in index.values())))
    finally:
        if changed:
            pack_bundle(final_root / "data.mat", records, index, random_inputs,
                        build_selection(args.smoke), metadata)
    incomplete = [run["run_id"] for run in selected if index[run["run_id"]]["status"] != "completed"]
    if not incomplete:
        cleanup_workspace(work, final_root)
    print(f"Saved {len(records)} actual runs in {final_root / 'data.mat'}.", flush=True)
    if incomplete:
        print("Incomplete configurations: " + ", ".join(incomplete), file=sys.stderr)
    return 1 if incomplete else 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        print(f"3D experiment runner: {error}", file=sys.stderr)
        raise SystemExit(1)
