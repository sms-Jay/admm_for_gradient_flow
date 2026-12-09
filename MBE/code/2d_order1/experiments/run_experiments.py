#!/usr/bin/env python3
"""Run the selected 2D SS/NSS suite through the C++ executable.

Python prepares inputs, resumes checkpoints and packs the shared MAT bundle.
Old runs already in that bundle are preserved as archived records, never
selected implicitly. All plots and residual regressions remain in MATLAB.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

from manifest import Experiment, build_manifest
from compact_results import pack_existing, restore_bundle

CODE_DIRECTORY = Path(__file__).resolve().parents[1]
MODEL_DIRECTORY = CODE_DIRECTORY.parents[1]
BUILD_DIRECTORY = MODEL_DIRECTORY / "build" / CODE_DIRECTORY.name
DOC_DIRECTORY = MODEL_DIRECTORY / "doc" / CODE_DIRECTORY.name
INDEX_COLUMNS = [
    "run_id",
    "case_id",
    "study_id",
    "method",
    "model",
    "beta",
    "variant",
    "status",
    "Nx",
    "Ny",
    "Lx",
    "Ly",
    "epsilon",
    "epsilon_squared",
    "mobility",
    "dt",
    "effective_dt",
    "T",
    "rho",
    "alpha",
    "result_dir",
    "cpu_seconds",
    "completed_T",
    "message",
    "export_status",
    "export_message",
]
ACCURACY_COLUMNS = [
    "study_id",
    "case_id",
    "method",
    "error_kind",
    "x_key",
    "x_value",
    "expected_order",
    "Nx",
    "Ny",
    "dt",
    "h",
    "error_l2",
    "error_linf",
    "cpu_seconds",
    "status",
    "run_id",
    "max_error_l2",
    "reference_run_id",
    "reference_difference_l2",
    "reference_certified",
    "reference_cpu_seconds",
]


def write_json(filename, value):
    filename.parent.mkdir(parents=True, exist_ok=True)
    temporary = filename.with_name(filename.name + ".tmp")
    temporary.write_text(
        json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
    )
    temporary.replace(filename)


def write_csv(filename, columns, rows):
    filename.parent.mkdir(parents=True, exist_ok=True)
    temporary = filename.with_name(filename.name + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(filename)


def read_csv(filename):
    if not filename.exists():
        return []
    with filename.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(filename):
    return json.loads(filename.read_text(encoding="utf-8"))


def solver_method(parameters):
    method = parameters.get("method", "ADMM")
    if parameters.get("admm_line_search", False):
        if method == "PSD":
            raise ValueError("ADMM line search cannot be enabled for PSD.")
        if method == "ADMM":
            return "ADMM_J"
    return method


def nonlinear_iteration_count(row, method):
    """Read generic iteration counts without labelling PSD iterations as ADMM."""
    specific = "psd_iterations" if method == "PSD" else "admm_iterations"
    for name in ("nonlinear_iterations", specific):
        value = float(row.get(name, "nan"))
        if math.isfinite(value) and value >= 0 and value.is_integer():
            return int(value)
    return math.nan


def scalar(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return format(value, ".17g")
    return str(value)


def config_values(experiment):
    values = dict(
        experiment.parameters,
        run_id=experiment.run_id,
        case_id=experiment.case_id,
        study_id=experiment.study_id,
        variant=experiment.variant,
    )
    if solver_method(experiment.parameters) != "ADMM":
        values["method"] = solver_method(experiment.parameters)
    return values


def write_config(filename, values):
    filename.parent.mkdir(parents=True, exist_ok=True)
    text = "# Prepared before solving; all time values are physical times.\n"
    text += "".join(f"{key}={scalar(value)}\n" for key, value in values.items())
    filename.write_text(text, encoding="utf-8")


def source_fingerprint():
    digest = hashlib.sha256()
    for folder in (
        CODE_DIRECTORY / "include",
        CODE_DIRECTORY / "src",
        CODE_DIRECTORY / "experiments",
        CODE_DIRECTORY / "matlab",
    ):
        for filename in sorted(folder.rglob("*")) if folder.exists() else []:
            if filename.is_file() and filename.suffix in (".h", ".cpp", ".py", ".m"):
                digest.update(filename.relative_to(CODE_DIRECTORY).as_posix().encode("utf-8"))
                digest.update(filename.read_bytes())
    return digest.hexdigest()


def environment_info():
    versions = {}
    for name in ("numpy", "scipy"):
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = "not installed"
    cache_values = {}
    cache = BUILD_DIRECTORY / "CMakeCache.txt"
    if cache.exists():
        for line in cache.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith(("CMAKE_CXX_COMPILER:", "CMAKE_BUILD_TYPE:", "OpenMP_CXX_FLAGS:")):
                key, value = line.split("=", 1)
                cache_values[key] = value
    return dict(
        prepared_at_utc=datetime.now(timezone.utc).isoformat(),
        python=sys.version,
        python_executable=sys.executable,
        dependencies=versions,
        operating_system=platform.platform(),
        machine=platform.machine(),
        processor=platform.processor(),
        logical_cpus=os.cpu_count(),
        omp_environment={
            key: os.environ.get(key)
            for key in ("OMP_NUM_THREADS", "OMP_DYNAMIC", "OMP_PROC_BIND", "OMP_PLACES")
        },
        cmake_cache=cache_values,
        source_sha256=source_fingerprint(),
        spatial_backend="ccfd_lifted4",
        fft_backend="cached_radix2_or_bluestein",
        time_convention="dt=tau physical; effective_dt=mobility*tau",
        timing_convention="cpu_seconds is the C++ elapsed wall-clock total, not process CPU usage",
        error_convention="absolute discrete L2 with h_x*h_y; Linf maximum point error",
    )


def index_record(experiment):
    p = experiment.parameters
    return dict(
        run_id=experiment.run_id,
        case_id=experiment.case_id,
        study_id=experiment.study_id,
        method=solver_method(p),
        model=p.get("model", "SS"),
        beta=p.get("beta", math.nan) if p.get("model", "SS") == "NSS" else math.nan,
        variant=experiment.variant,
        status="not_run",
        Nx=p["Nx"],
        Ny=p["Ny"],
        Lx=p["Lx"],
        Ly=p["Ly"],
        epsilon=p["epsilon"],
        epsilon_squared=p["epsilon"] ** 2,
        mobility=p["mobility"],
        dt=p["tau"],
        effective_dt=p["mobility"] * p["tau"],
        T=p["T"],
        rho=p["rho"],
        alpha=p["alpha"],
        result_dir=f"runs/{experiment.run_id}",
        cpu_seconds="NaN",
        completed_T=0,
        message="Configuration declared; numerical solve has not been run.",
        export_status="not_run",
        export_message="",
    )


def load_records(root, manifest):
    existing = {row["run_id"]: row for row in read_csv(root / "run_index.csv")}
    for record in existing.values():
        record.setdefault("model", "SS")
        record.setdefault("beta", "NaN")
    for experiment in manifest:
        if experiment.run_id not in existing:
            existing[experiment.run_id] = index_record(experiment)
    return existing


def numerical_dependencies():
    try:
        import numpy as np
        from scipy.io import savemat
    except ImportError as error:
        raise RuntimeError(
            "Running/exporting experiments requires NumPy and SciPy. "
            "Install experiments/requirements.txt; --list/--prepare need only Python.",
        ) from error
    return np, savemat


def read_field(filename, experiment, np):
    values = np.genfromtxt(filename, delimiter=",", names=True, encoding="utf-8")
    values = np.atleast_1d(values)
    nx, ny = experiment.parameters["Nx"], experiment.parameters["Ny"]
    if len(values) != nx * ny or "u" not in values.dtype.names:
        raise ValueError(f"Wrong field shape/schema: {filename}")
    x = (np.arange(nx) + 0.5) * experiment.parameters["Lx"] / nx
    y = (np.arange(ny) + 0.5) * experiment.parameters["Ly"] / ny
    if "x" in values.dtype.names and "y" in values.dtype.names:
        if not (np.allclose(
            values["x"].reshape(ny, nx),
            x[None, :],
            rtol=1e-12,
            atol=1e-14,
        )
            and np.allclose(
                values["y"].reshape(ny, nx),
                y[:, None],
                rtol=1e-12,
                atol=1e-14,
            )):
            raise ValueError(f"Field coordinates do not have y-row/x-column orientation: {filename}")
    return {name: values[name].reshape(ny, nx) for name in values.dtype.names}


def periodic_bilinear_cell_centers(base, nx, ny, np):
    """Second-order periodic transfer of point samples, without mean shifting."""
    base_ny, base_nx = base.shape
    px = (np.arange(nx) + 0.5) * base_nx / nx - 0.5
    py = (np.arange(ny) + 0.5) * base_ny / ny - 0.5
    ix, iy = np.floor(px).astype(int), np.floor(py).astype(int)
    wx, wy = px - ix, py - iy
    lower = ((1 - wx)[None, :] * base[iy[:, None] % base_ny, ix[None, :] % base_nx]
        + wx[None, :] * base[iy[:, None] % base_ny, (ix[None, :] + 1) % base_nx])
    upper = ((1 - wx)[None, :] * base[(iy[:, None] + 1) % base_ny, ix[None, :] % base_nx]
        + wx[None, :] * base[(iy[:, None] + 1) % base_ny, (ix[None, :] + 1) % base_nx])
    return (1 - wy)[:, None] * lower + wy[:, None] * upper


def prepare_random_input(root, experiment, np, savemat):
    base_n = experiment.metadata.get("random_base_n")
    if base_n is None:
        return None
    seed = experiment.parameters["seed"]
    base_case = experiment.metadata.get("random_base_case", experiment.case_id)
    base_path = root / "inputs" / f"{base_case}_base_N{base_n}_seed{seed}.npy"
    if not base_path.exists():
        generator = np.random.Generator(np.random.PCG64(seed))
        amplitude = experiment.parameters["random_amplitude"]
        base = generator.uniform(-amplitude, amplitude, size=(base_n, base_n))
        np.save(base_path, base, allow_pickle=False)
    base = np.load(base_path, allow_pickle=False)
    nx, ny = experiment.parameters["Nx"], experiment.parameters["Ny"]
    field = base if base.shape == (ny, nx) else periodic_bilinear_cell_centers(base, nx, ny, np)
    filename = root / "inputs" / f"{experiment.run_id}.csv"
    x = (np.arange(nx) + 0.5) * experiment.parameters["Lx"] / nx
    y = (np.arange(ny) + 0.5) * experiment.parameters["Ly"] / ny
    with filename.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["x", "y", "u"])
        for j in range(ny):
            writer.writerows(
                (
                    format(x[i], ".17g"),
                    format(y[j], ".17g"),
                    format(field[j, i], ".17g"),
                )
                for i in range(nx)
            )
    return filename.resolve()


def record_export(root, experiment, records, np, savemat):
    record = records[experiment.run_id]
    directory = root / "runs" / experiment.run_id
    if not (directory / "initial.csv").exists():
        record.update(export_status="not_run", export_message="No numerical initial field is available.")
        return
    record.update(
        export_status="completed",
        export_message="Included in the consolidated data.mat export.",
    )


def last_accepted_time(directory):
    # Stream the often long diagnostics file rather than loading every step.
    result = 0.0
    filename = directory / "diagnostics.csv"
    if filename.exists():
        with filename.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                if row.get("accepted") in ("1", "true"):
                    result = max(result, float(row["t"]))
    return result


def has_requested_inner_history(directory, experiment):
    requested_step = int(experiment.parameters.get("inner_history_step", 0))
    if requested_step == 0:
        return True
    history = read_csv(directory / "inner_history.csv")
    if not history:
        return False
    try:
        required = {
            "physical_step",
            "k",
            "pde_scaled_norm",
            "equation_residual_norm",
            "dt",
            "physical_time",
            "pde_tolerance",
            "accepted",
        }
        if not required.issubset(history[0]):
            return False
        if any(int(float(row["physical_step"])) != requested_step for row in history):
            return False
        iterations = [int(float(row["k"])) for row in history]
        residuals = [float(row["pde_scaled_norm"]) for row in history]
        equation_residuals = [float(row["equation_residual_norm"]) for row in history]
        if iterations != list(range(iterations[-1] + 1)) or (
            len(iterations) < 2 and solver_method(experiment.parameters) != "PSD"
        ):
            return False
        if any(not math.isfinite(value) or value < 0 for value in residuals + equation_residuals):
            return False
        dt = float(experiment.parameters["tau"])
        expected_time = requested_step * dt
        roundoff = 64 * sys.float_info.epsilon * max(1.0, abs(expected_time))
        if any(
            not math.isclose(float(row["dt"]), dt, rel_tol=0.0, abs_tol=roundoff)
            or not math.isclose(
                float(row["physical_time"]),
                expected_time,
                rel_tol=0.0,
                abs_tol=roundoff,
            )
            for row in history
        ):
            return False
        tolerance = float(history[-1]["pde_tolerance"])
        if not math.isfinite(tolerance) or tolerance < 0:
            return False
        if history[-1].get("accepted") not in ("1", "true"):
            return False
        accepted = [
            row
            for row in read_csv(directory / "diagnostics.csv")
            if int(float(row["step"])) == requested_step
            and row.get("accepted") in ("1", "true")
        ]
        return bool(accepted) and iterations[-1] == nonlinear_iteration_count(
            accepted[-1], solver_method(experiment.parameters),
        )
    except (KeyError, ValueError, OverflowError):
        return False


def norm_errors(difference, experiment, np):
    p = experiment.parameters
    area = p["Lx"] * p["Ly"] / (p["Nx"] * p["Ny"])
    return float(np.sqrt(area * np.sum(difference ** 2))), float(np.max(np.abs(difference)))


def snapshot_paths(root, experiment):
    directory = root / "runs" / experiment.run_id
    result = {}
    for row in read_csv(directory / "snapshots" / "index.csv"):
        filename = directory / row["file"]
        if not filename.exists():
            filename = directory / "snapshots" / row["file"]
        result[float(row["t"])] = filename
    return result


def matching_time(target, times):
    # This tolerance recognizes floating-point representations of the same
    # intended grid time. It does not substitute a neighboring time level.
    return next(
        (
            value
            for value in times
            if abs(target - value) <= 64 * sys.float_info.epsilon * max(1, abs(target))
        ),
        None,
    )


def accuracy_row(experiment, records, kind, x_key, expected, error=(math.nan, math.nan), **extra):
    p, record = experiment.parameters, records[experiment.run_id]
    row = dict(
        study_id=experiment.study_id,
        case_id=experiment.case_id,
        method=solver_method(p),
        error_kind=kind,
        x_key=x_key,
        x_value=p["tau"] if x_key == "dt" else p["Lx"] / p["Nx"],
        expected_order=expected,
        Nx=p["Nx"],
        Ny=p["Ny"],
        dt=p["tau"],
        h=p["Lx"] / p["Nx"],
        error_l2=error[0],
        error_linf=error[1],
        cpu_seconds=record["cpu_seconds"],
        status=record["status"],
        run_id=experiment.run_id,
        max_error_l2=math.nan,
        reference_run_id="",
        reference_difference_l2=math.nan,
        reference_certified=False,
        reference_cpu_seconds=math.nan,
    )
    row.update(extra)
    return row


def remove_completed_workspace(root, final_root):
    """Delete only this driver's generated .work folder after MAT validation."""
    expected = final_root.resolve() / ".work"
    if root.is_symlink() or root.resolve() != expected or not (root / ".mbe_work").is_file():
        raise ValueError("Refusing to clean a workspace outside this result directory.")
    if any(path.is_symlink() for path in root.rglob("*")):
        raise ValueError("Refusing to recursively clean a workspace containing symbolic links.")
    shutil.rmtree(root)


def run_one(root, experiment, executable, records, args, np, savemat):
    directory = root / "runs" / experiment.run_id
    record = records.setdefault(experiment.run_id, index_record(experiment))
    completed = last_accepted_time(directory)
    if record["status"] == "completed" and completed >= experiment.parameters["T"] * (1 - 1e-12):
        if args.resume:
            if not has_requested_inner_history(directory, experiment):
                raise ValueError(
                    f"{experiment.run_id}: completed data lack the requested inner history; "
                    "retain the saved result and use a new run identifier to regenerate it.",
                )
            record_export(root, experiment, records, np, savemat)
            return
        raise ValueError(f"{experiment.run_id} already completed; use --resume or another --results root.")
    has_started = (directory / "diagnostics.csv").exists()
    if has_started and not args.resume:
        raise ValueError(
            f"{experiment.run_id} has existing numerical output; use --resume or another result root.",
        )
    input_file = prepare_random_input(root, experiment, np, savemat)
    values = config_values(experiment)
    if input_file:
        values["initial_file"] = str(input_file)
    config_file = root / "configs" / f"{experiment.run_id}.cfg"
    targets = [experiment.parameters["T"]]
    for target in targets:
        values["T"] = target
        full_times = [float(value) for value in experiment.parameters["snapshot_times"].split(",")]
        actual_times = sorted(set([value for value in full_times if value <= target] + [target]))
        values["snapshot_times"] = ",".join(format(value, ".17g") for value in actual_times)
        write_config(config_file, values)
        command = [
            str(executable),
            "--config",
            str(config_file.resolve()),
            "--run-directory",
            str(directory.resolve()),
        ]
        if has_started:
            command.append("--resume")
        info = read_json(directory / "config.json")
        executable_hash = hashlib.sha256(executable.read_bytes()).hexdigest()
        if has_started and info.get("executable_sha256", executable_hash) != executable_hash:
            raise ValueError(f"Executable changed during {experiment.run_id}; use another results root.")
        info["executable_sha256"] = executable_hash
        info["actual_command"] = command
        info["actual_configuration"] = values
        if input_file:
            info["initial_file"] = str(input_file)
            info["initial_sha256"] = hashlib.sha256(input_file.read_bytes()).hexdigest()
        write_json(directory / "config.json", info)
        print(f"Running {experiment.run_id}: physical T={target:g}, dt={values['tau']:g}", flush=True)
        start = time.perf_counter()
        process = subprocess.run(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            check=False,
        )
        if process.stdout.strip():
            print(process.stdout.strip(), flush=True)
        external_seconds = time.perf_counter() - start
        summary_path = directory / "summary.json"
        summary = read_json(summary_path) if summary_path.exists() else {}
        completed = last_accepted_time(directory)
        raw_status = summary.get("status", "failed")
        status = raw_status if raw_status in ("completed", "failed", "roundoff_limited") else "failed"
        if process.returncode != 0 and status == "completed":
            status = "failed"
        if status == "completed" and completed < experiment.parameters["T"] * (1 - 1e-12):
            status = "not_run"
        record.update(status=status, completed_T=completed,
            # Checkpoints carry accumulated elapsed wall time.
            cpu_seconds=float(summary.get("cpu_seconds", external_seconds)),
            message=summary.get("message", f"C++ exit code {process.returncode}"))
        write_csv(root / "run_index.csv", INDEX_COLUMNS, records.values())
        record_export(root, experiment, records, np, savemat)
        has_started = True
        if raw_status != "completed" or process.returncode != 0:
            print(f"  status={record['status']}; full history retained in {directory}", flush=True)
            break
    # Keep the declared configuration beside its actual C++ output.
    write_config(
        config_file,
        dict(config_values(experiment), **({"initial_file": str(input_file)} if input_file else {})),
    )


def prepare(root, selected, records, provenance):
    for folder in ("runs", "configs", "inputs"):
        (root / folder).mkdir(parents=True, exist_ok=True)
    for experiment in selected:
        write_config(root / "configs" / f"{experiment.run_id}.cfg", config_values(experiment))
        directory = root / "runs" / experiment.run_id
        directory.mkdir(exist_ok=True)
        metadata_file = directory / "config.json"
        if metadata_file.exists() and (directory / "diagnostics.csv").exists():
            old = read_json(metadata_file)
            previous = dict(old.get("declared_parameters", old.get("parameters", {})))
            requested = dict(experiment.parameters)
            for key in ("compact_output", "checkpoint_keep", "checkpoint_every", "save_every", "inner_history_step"):
                previous.pop(key, None)
                requested.pop(key, None)
            if previous != requested:
                raise ValueError(f"Executed configuration changed for {experiment.run_id}; use another run identifier.")
        else:
            write_json(metadata_file, dict(config_values(experiment), parameters=experiment.parameters,
                       declared_parameters=experiment.parameters, priority=experiment.priority,
                       method=solver_method(experiment.parameters), experiment_metadata=experiment.metadata,
                       provenance=provenance))
    write_csv(root / "run_index.csv", INDEX_COLUMNS, records.values())


def merge_table(root, filename, columns, new_rows, keys):
    """Update selected derived rows while retaining every archived row."""
    rows = {tuple(row.get(key, "") for key in keys): row for row in read_csv(root / filename)}
    for row in new_rows:
        rows[tuple(str(row.get(key, "")) for key in keys)] = row
    write_csv(root / filename, columns, rows.values())


def collect_accuracy(root, active, records):
    rows = []
    for run in active:
        kind = run.parameters.get("source", "none")
        if kind == "none":
            continue
        axis = run.metadata.get("accuracy_axis", "h" if "space" in run.study_id else "dt")
        errors, maximum = (math.nan, math.nan), math.nan
        path = root / "runs" / run.run_id / "summary.json"
        if path.exists() and records[run.run_id]["status"] == "completed":
            summary = read_json(path)
            errors = tuple(float(summary.get(name, math.nan)) for name in ("error_l2", "error_linf"))
            maximum = summary.get("max_error_l2", math.nan)
        rows.append(accuracy_row(run, records, kind, axis, 2 if axis == "h" else 1,
                                 errors, max_error_l2=maximum))
    merge_table(root, "accuracy.csv", ACCURACY_COLUMNS, rows, ("run_id",))


def collect_solver_comparisons(root, active, records, np):
    groups = {}
    for run in active:
        if run.parameters["source"] == "none" and run.parameters["initial_condition"] == "literature_two_mode":
            p = run.parameters
            key = (p.get("model", "SS"), p["Nx"], p["Ny"], p["tau"])
            groups.setdefault(key, {})[solver_method(p)] = run
    rows = []
    for group in groups.values():
        baseline = group.get("ADMM")
        if baseline is None or records[baseline.run_id]["status"] != "completed":
            continue
        reference_paths = snapshot_paths(root, baseline)
        for method in ("ADMM_J", "PSD"):
            run = group.get(method)
            if run is None or records[run.run_id]["status"] != "completed":
                continue
            for actual_time, filename in snapshot_paths(root, run).items():
                reference_time = matching_time(actual_time, reference_paths)
                if reference_time is None or actual_time <= 0:
                    continue
                actual = read_field(filename, run, np)
                reference = read_field(reference_paths[reference_time], baseline, np)
                l2, linf = norm_errors(actual["u"] - reference["u"], run, np)
                energy_difference = math.nan
                if "energy_density" in actual and "energy_density" in reference:
                    area = run.parameters["Lx"] * run.parameters["Ly"]
                    energy_difference = area * float(np.mean(actual["energy_density"] - reference["energy_density"]))
                rows.append(dict(study_id=run.study_id, run_id=run.run_id,
                                 reference_run_id=baseline.run_id, t=actual_time, reference_t=reference_time,
                                 error_l2=l2, error_linf=linf, energy_difference=energy_difference,
                                 transfer="same_grid", status="reference_comparison"))
    columns = ["study_id", "run_id", "reference_run_id", "t", "reference_t", "error_l2", "error_linf",
               "energy_difference", "transfer", "status"]
    # Normalize numeric key spelling before merging CSV strings and new floats.
    previous = read_csv(root / "solution_comparisons.csv")
    indexed = {(row["run_id"], row["reference_run_id"], float(row["t"])): row for row in previous}
    for row in rows:
        indexed[(row["run_id"], row["reference_run_id"], float(row["t"]))] = row
    write_csv(root / "solution_comparisons.csv", columns, indexed.values())


def report(root, records, active):
    selected_ids = {run.run_id for run in active}
    counts = {status: sum(records[run_id]["status"] == status for run_id in selected_ids)
              for status in ("completed", "failed", "roundoff_limited", "not_run")}
    print("Selected suite: " + ", ".join(f"{key}={value}" for key, value in counts.items()), flush=True)
    quality = []
    for run_id in sorted(selected_ids):
        record = records[run_id]
        path = root / record["result_dir"] / "diagnostics.csv"
        if not path.exists():
            continue
        solver = record.get("method", "ADMM")
        maxima = {name: math.nan for name in ("mean_error", "mass_error", "pde_scaled_norm")}
        previous_energy, max_increase = None, math.nan
        accepted_steps = rejected_steps = total = maximum = 0
        for row in read_csv(path):
            if row.get("accepted") not in ("1", "true"):
                rejected_steps += 1
                continue
            for key in maxima:
                value = float(row.get(key, "nan"))
                if math.isfinite(value):
                    maxima[key] = value if not math.isfinite(maxima[key]) else max(maxima[key], value)
            energy = float(row.get("energy", "nan"))
            if previous_energy is not None and math.isfinite(energy):
                delta = energy - previous_energy
                max_increase = delta if not math.isfinite(max_increase) else max(max_increase, delta)
            if math.isfinite(energy):
                previous_energy = energy
            if int(row["step"]) > 0:
                accepted_steps += 1
                count = nonlinear_iteration_count(row, solver)
                if math.isfinite(count):
                    total += int(count)
                    maximum = max(maximum, int(count))
        mean = total / accepted_steps if accepted_steps else math.nan
        quality.append(dict(run_id=run_id, method=solver, accepted_steps=accepted_steps,
                            rejected_rows=rejected_steps, max_mean_error=maxima["mean_error"],
                            max_mass_error=maxima["mass_error"], max_pde_scaled_norm=maxima["pde_scaled_norm"],
                            maximum_energy_increment=max_increase, nonlinear_iterations_total=total,
                            nonlinear_iterations_max=maximum, nonlinear_iterations_mean=mean,
                            admm_iterations_total=total if solver != "PSD" else math.nan,
                            admm_iterations_max=maximum if solver != "PSD" else math.nan,
                            admm_iterations_mean=mean if solver != "PSD" else math.nan,
                            psd_iterations_total=total if solver == "PSD" else math.nan,
                            psd_iterations_max=maximum if solver == "PSD" else math.nan,
                            psd_iterations_mean=mean if solver == "PSD" else math.nan))
    columns = ["run_id", "method", "accepted_steps", "rejected_rows", "max_mean_error", "max_mass_error",
               "max_pde_scaled_norm", "maximum_energy_increment", "nonlinear_iterations_total",
               "nonlinear_iterations_max", "nonlinear_iterations_mean", "admm_iterations_total",
               "admm_iterations_max", "admm_iterations_mean", "psd_iterations_total", "psd_iterations_max",
               "psd_iterations_mean"]
    merge_table(root, "quality_summary.csv", columns, quality, ("run_id",))


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--list", action="store_true", help="List selected configurations without solving")
    action.add_argument("--prepare", action="store_true", help="Write configurations without solving (default)")
    action.add_argument("--run", action="store_true", help="Run the C++ executable")
    action.add_argument("--export-only", action="store_true", help="Repack existing selected output")
    parser.add_argument("--results", type=Path, default=DOC_DIRECTORY / "results")
    parser.add_argument("--executable", type=Path, default=BUILD_DIRECTORY / "mbe2d_experiments.exe")
    parser.add_argument("--priority", choices=("P0", "P1", "P2", "all"), default="all")
    parser.add_argument("--case", action="append", default=[])
    parser.add_argument("--study", action="append", default=[])
    parser.add_argument("--run-id", action="append", default=[])
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--suite-model", choices=("all", "SS", "NSS"), default="all")
    parser.add_argument("--suite-category", choices=("all", "accuracy", "coarsening", "efficiency"), default="all")
    parser.add_argument("--resume", action="store_true")
    return parser.parse_args()


def select_experiments(args, active):
    suite = read_json(CODE_DIRECTORY / "experiments" / "selected_suite.json")
    required = set()
    for model, studies in suite["models"].items():
        if args.suite_model not in ("all", model):
            continue
        if args.suite_category in ("all", "accuracy"):
            for key in ("time", "space", "space_half_dt"):
                required.update(studies["accuracy"].get(key, []))
        for category in ("coarsening", "efficiency"):
            if args.suite_category in ("all", category):
                required.update(item["run_id"] for item in studies[category])
    known = {run.run_id for run in active}
    if required - known:
        raise ValueError("Undeclared selected configurations: " + ", ".join(sorted(required - known)))
    if set(args.run_id) - known:
        raise ValueError("Run identifiers outside the active selected suite are archived, not runnable here.")
    limit = {"P0": 0, "P1": 1, "P2": 2, "all": 2}[args.priority]
    chosen = [run for run in active if run.run_id in required and int(run.priority[1]) <= limit
              and (not args.case or run.case_id in args.case)
              and (not args.study or run.study_id in args.study)
              and (not args.run_id or run.run_id in args.run_id)]
    if not chosen:
        raise ValueError("No active selected configurations match the requested filters.")
    return chosen


def run_batch(args, root):
    if args.threads < 0:
        raise ValueError("threads must be nonnegative")
    active = build_manifest()
    selected = select_experiments(args, active)
    if args.list:
        for run in selected:
            p = run.parameters
            print(f"{run.run_id:38s} {run.priority} N={p['Nx']:<4d} tau={p['tau']:.10g} T={p['T']:g}")
        return 0
    manifest = list(active)
    known = {run.run_id for run in manifest}
    for item in read_json(root / "declared_manifest.json") if (root / "declared_manifest.json").exists() else []:
        if item["run_id"] not in known:
            manifest.append(Experiment(**item))
            known.add(item["run_id"])
    records = load_records(root, manifest)
    selected_ids = {run.run_id for run in selected}
    for run in manifest:
        path = root / "runs" / run.run_id
        if run.run_id in selected_ids:
            run.parameters["num_threads"] = args.threads
        if (path / "diagnostics.csv").exists() and (path / "config.json").exists():
            previous = read_json(path / "config.json")
            run.parameters["num_threads"] = int(previous.get("declared_parameters", previous.get("parameters", {}))
                                                  .get("num_threads", args.threads))
    provenance = environment_info()
    prepare(root, selected, records, provenance)
    write_json(root / "declared_manifest.json", [asdict(run) for run in manifest])
    if not args.run and not args.export_only:
        report(root, records, active)
        print(f"Prepared {len(selected)} configurations; no numerical solve was run.")
        return 0
    np, savemat = numerical_dependencies()
    executable = args.executable.resolve()
    if args.run and not executable.is_file():
        raise FileNotFoundError(f"Build the C++ experiment target first: {executable}")
    try:
        for experiment in selected:
            if args.run:
                run_one(root, experiment, executable, records, args, np, savemat)
            else:
                record_export(root, experiment, records, np, savemat)
        collect_accuracy(root, active, records)
        collect_solver_comparisons(root, active, records, np)
    finally:
        write_csv(root / "run_index.csv", INDEX_COLUMNS, records.values())
        write_json(root / "declared_manifest.json", [asdict(run) for run in manifest])
        report(root, records, active)
    return int(any(records[run.run_id]["status"] in ("failed", "roundoff_limited") for run in selected))


def main():
    args = parse_arguments()
    active = build_manifest()
    select_experiments(args, active)  # Validate before materializing a large bundle.
    final_root = args.results.resolve()
    root = final_root / ".work"
    if args.list:
        return run_batch(args, root)
    if (final_root / "run_index.csv").exists():
        raise ValueError("Consolidate the earlier expanded layout into data.mat before adding runs.")
    final_root.mkdir(parents=True, exist_ok=True)
    if root.exists() and (root.is_symlink() or not (root / ".mbe_work").exists()):
        raise ValueError("The existing .work directory does not belong to this driver.")
    if not root.exists():
        if (final_root / "data.mat").exists():
            restore_bundle(final_root / "data.mat", root)
        else:
            root.mkdir()
        (root / ".mbe_work").write_text("Generated MBE experiment workspace.\n", encoding="utf-8")
    try:
        return run_batch(args, root)
    finally:
        if (root / "run_index.csv").exists():
            counts = pack_existing(root, final_root / "data.mat")
            records = read_csv(root / "run_index.csv")
            resumable = any(row.get("status") != "completed"
                            and any((root / row["result_dir"] / "checkpoint").glob("*.bin"))
                            for row in records)
            if not resumable:
                remove_completed_workspace(root, final_root)
            print(f"Saved {counts['run_count']} configurations in {final_root / 'data.mat'}; "
                  + ("recoverable checkpoints remain in .work." if resumable else "temporary files removed."))


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        print(f"Experiment driver: {error}", file=sys.stderr)
        raise SystemExit(1)
