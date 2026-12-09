"""Consolidate plotting/table data into one portable MAT file.

No plotting or numerical time stepping happens here. A finished experiment
keeps data.mat; TXT tables and PDF figures are produced by MATLAB. The old
file interface is materialized only in .work while another batch is active.
"""

from __future__ import annotations

import argparse
import csv
from itertools import chain
import json
import math
from pathlib import Path


TABLE_NAMES = (
    "run_index",
    "accuracy",
    "solution_comparisons",
    "quality_summary",
    "coarsening_windows",
    "reference_certification",
)
RUN_FIELDS = (
    "run_id",
    "config_json",
    "summary_json",
    "build_info_json",
    "x",
    "y",
    "snapshot_times",
    "U",
    "DeltaU",
    "energy_density",
    "slope_sq",
    "initial_condition",
    "final_fields",
    "diagnostics",
    "inner_history",
    "frozen_problem",
)


def dependencies():
    import numpy as np
    from scipy.io import loadmat, savemat
    return np, loadmat, savemat


def read_rows(path):
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def numeric_csv_columns(path, np):
    """Read numeric diagnostics as MATLAB columns without per-row dictionaries."""
    if not path.exists():
        return {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        header = stream.readline()
        if not header:
            return {}
        names = next(csv.reader([header]))
        if not names or any(not name for name in names) or len(set(names)) != len(names):
            raise ValueError(f"Invalid numeric CSV header: {path}")
        first_line = stream.readline()
        if not first_line:
            return {}

        def checked_lines():
            for line_number, line in enumerate(chain((first_line,), stream), start=2):
                if not line.strip():
                    raise ValueError(f"Empty numeric CSV row at {path}:{line_number}")
                yield line

        try:
            values = np.loadtxt(checked_lines(), delimiter=",", comments=None, ndmin=2)
        except ValueError as error:
            raise ValueError(f"Invalid numeric CSV data in {path}: {error}") from error
    if values.shape[1] != len(names):
        raise ValueError(f"Numeric CSV column count does not match its header: {path}")
    return {name: values[:, index:index + 1] for index, name in enumerate(names)}


def read_json(path, default=None):
    return json.loads(path.read_text(encoding="utf-8-sig")) if path.exists() else default


def json_text(value):
    return json.dumps(
        value,
        ensure_ascii=False,
        separators=(",", ":"),
        allow_nan=False,
    )


def rows_to_columns(rows, np):
    """MATLAB scalar struct: every field has exactly N rows."""
    if not rows:
        return {}
    columns = list(dict.fromkeys(key for row in rows for key in row))
    output = {}
    for name in columns:
        values = [row.get(name, "") for row in rows]
        try:
            numeric = [float(value) if value not in ("", None) else math.nan for value in values]
        except (ValueError, TypeError):
            output[name] = np.asarray(
                [str(value) if value is not None else "" for value in values],
                dtype=object,
            ).reshape(
                -1,
                1,
            )
        else:
            output[name] = np.asarray(numeric, dtype=float).reshape(-1, 1)
    return output


def struct_array(items, fields, np):
    result = np.empty((1, len(items)), dtype=[(field, object) for field in fields])
    for index, item in enumerate(items):
        for field in fields:
            result[field][0, index] = item.get(field, np.empty((0, 0)))
    return result


def field_csv(path, nx, ny, np):
    values = np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8-sig"))
    if values.size != nx * ny or not values.dtype.names or "u" not in values.dtype.names:
        raise ValueError(f"Invalid field shape: {path}")
    return {name: values[name].reshape(ny, nx) for name in values.dtype.names}


def pack_existing(source_root, destination_mat=None, *, include_run_ids=None):
    """Pack results, optionally limited to selected runs, without removing sources."""
    np, loadmat, savemat = dependencies()
    root = Path(source_root).resolve()
    destination = Path(destination_mat).resolve() if destination_mat else root / "data.mat"
    index = read_rows(root / "run_index.csv")
    if include_run_ids is not None:
        included = set(include_run_ids)
        index = [row for row in index if row["run_id"] in included]
    relevant = [
        row
        for row in index
        if row.get("status") != "not_run"
        or (root / row.get("result_dir", "") / "config.json").is_file()
        or (root / row.get("result_dir", "") / "diagnostics.csv").is_file()
    ]
    identities = {row["run_id"] for row in relevant}
    payload = {"format_version": np.asarray([[2]], dtype=np.int32)}
    for name in TABLE_NAMES:
        rows = relevant if name == "run_index" else read_rows(root / f"{name}.csv")
        if name != "run_index":
            rows = [
                row
                for row in rows
                if (not row.get("run_id") or row["run_id"] in identities)
                and (row.get("status") != "not_run")
            ]
        if rows:
            payload[name] = rows_to_columns(rows, np)
    runs, snapshot_count, diagnostic_rows = [], 0, 0
    provenance = {}
    for row in relevant:
        directory = root / row["result_dir"]
        config = read_json(directory / "config.json", {})
        summary = read_json(directory / "summary.json", {})
        p = config.get("parameters", config.get("actual_configuration", config))
        nx, ny = int(float(row["Nx"])), int(float(row["Ny"]))
        lx, ly = float(row["Lx"]), float(row["Ly"])
        item = {
            "run_id": row["run_id"],
            "config_json": json_text(config),
            "summary_json": json_text(summary),
            "build_info_json": json_text(read_json(directory / "build_info.json", {})),
            "x": ((np.arange(nx) + .5) * lx / nx).reshape(-1, 1),
            "y": ((np.arange(ny) + .5) * ly / ny).reshape(-1, 1),
        }
        provenance.setdefault("original_environment", config.get("provenance", {}))
        diagnostics = numeric_csv_columns(directory / "diagnostics.csv", np)
        if diagnostics:
            diagnostic_rows += len(next(iter(diagnostics.values())))
        item["diagnostics"] = diagnostics
        item["inner_history"] = rows_to_columns(read_rows(directory / "inner_history.csv"), np)
        initial_path, final_path = directory / "initial.csv", directory / "final.csv"
        if initial_path.exists():
            initial = field_csv(initial_path, nx, ny, np)["u"]
            item["initial_condition"] = dict(
                U0=initial,
                seed=np.uint64(p.get("seed", 20261027)),
                initial_mean=float(initial.mean()),
                generator=config.get("experiment_metadata", {}).get(
                    "random_generator",
                    p.get("initial_condition", "unspecified"),
                ),
                transfer=config.get("experiment_metadata", {}).get(
                    "random_transfer",
                    "analytic_cell_center_sampling",
                ),
            )
        if final_path.exists():
            item["final_fields"] = field_csv(final_path, nx, ny, np)
        snapshots = read_rows(directory / "snapshots" / "index.csv")
        snapshots.sort(key=lambda sample: float(sample["t"]))
        times = [float(sample["t"]) for sample in snapshots]
        if len(set(times)) != len(times):
            raise ValueError(f"Duplicate actual snapshot times: {row['run_id']}")
        if snapshots:
            mappings = {
                "u": "U",
                "delta_u": "DeltaU",
                "energy_density": "energy_density",
                "slope_sq": "slope_sq",
            }
            arrays = {}
            expected = None
            for i, sample in enumerate(snapshots):
                path = directory / sample["file"]
                if not path.exists():
                    path = directory / "snapshots" / sample["file"]
                fields = field_csv(path, nx, ny, np)
                present = {name for name in mappings if name in fields}
                if expected is not None and present != expected:
                    raise ValueError(f"Inconsistent snapshot fields: {row['run_id']}")
                expected = present
                for field, name in mappings.items():
                    if field not in fields:
                        continue
                    if name not in arrays:
                        arrays[name] = np.empty((ny, nx, len(snapshots)), order="F")
                    arrays[name][:, :, i] = fields[field]
            item.update(arrays)
            item["snapshot_times"] = np.asarray(times).reshape(-1, 1)
            snapshot_count += len(times)
        if p.get("experiment_mode") == "frozen":
            frozen = {}
            if "initial_condition" in item:
                frozen["frozen_previous"] = item["initial_condition"]["U0"]
            for filename, name in (
                ("optimization_initial_guess.csv", "optimization_initial_guess"),
                ("exact_solution.csv", "exact_solution"),
            ):
                if (directory / filename).exists():
                    frozen[name] = field_csv(directory / filename, nx, ny, np)["u"]
            item["frozen_problem"] = frozen
        runs.append(item)
    manifest = read_json(root / "declared_manifest.json", [])
    provenance["declared_manifest"] = [entry for entry in manifest if entry["run_id"] in identities]
    provenance["data_convention"] = "MATLAB columns x/y; U is Ny by Nx by Ns; DeltaU=-K_hu"
    provenance["source_file_count"] = sum(
        path.is_file()
        for path in root.rglob("*")
        if path != destination
    )
    payload["metadata_json"] = json_text(provenance)
    payload["runs"] = struct_array(runs, RUN_FIELDS, np)
    bases = []
    inputs = root / "inputs"
    if inputs.exists():
        for path in sorted(inputs.glob("*_base_*.npy")):
            bases.append(dict(filename=path.name, values=np.load(path, allow_pickle=False)))
    if bases:
        payload["random_inputs"] = struct_array(bases, ("filename", "values"), np)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    savemat(
        temporary,
        payload,
        appendmat=False,
        do_compression=True,
        long_field_names=True,
    )
    verified = loadmat(temporary, variable_names=["format_version"])
    if int(verified["format_version"].item()) != 2:
        raise ValueError("The completed MAT bundle did not pass its format check.")
    temporary.replace(destination)
    return dict(
        run_count=len(runs),
        snapshot_count=snapshot_count,
        diagnostic_rows=diagnostic_rows,
        source_file_count=provenance["source_file_count"],
        bytes=destination.stat().st_size,
    )


def items(value):
    if isinstance(value, dict):
        return [value]
    if value is None:
        return []
    np, _, _ = dependencies()
    return [item for item in np.asarray(value, dtype=object).reshape(-1) if isinstance(item, dict)]


def columns_to_rows(columns):
    np, _, _ = dependencies()
    if not isinstance(columns, dict) or not columns:
        return []
    arrays = {key: np.asarray(value, dtype=object).reshape(-1) for key, value in columns.items()}
    lengths = {len(value) for value in arrays.values()}
    if len(lengths) != 1:
        raise ValueError("Inconsistent MAT table column lengths.")

    def cell_value(value):
        # scipy loads an empty MATLAB text cell as an empty array.
        if isinstance(value, np.ndarray):
            if value.size == 0:
                return ""
            if value.size != 1:
                raise ValueError("MAT table cells must contain scalar values.")
        return value.item() if hasattr(value, "item") else value

    return [
        {
            name: cell_value(values[i])
            for name, values in arrays.items()
        }
        for i in range(next(iter(lengths), 0))
    ]


def write_rows(path, rows):
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            formatted = {}
            for key, value in row.items():
                if isinstance(value, (int, float)):
                    formatted[key] = format(value, ".17g")
                else:
                    formatted[key] = value
            writer.writerow(formatted)


def write_field(path, x, y, fields):
    np, _, _ = dependencies()
    x, y = np.asarray(x).reshape(-1), np.asarray(y).reshape(-1)
    names = [name for name in ("u", "delta_u", "energy_density", "slope_sq") if name in fields]
    if "u" not in names:
        raise ValueError("Cannot restore a field without u.")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["x", "y"] + names)
        for j, yy in enumerate(y):
            for i, xx in enumerate(x):
                writer.writerow(
                    [format(float(xx), ".17g"), format(float(yy), ".17g")]
                    + [format(float(fields[name][j, i]), ".17g") for name in names],
                )


def restore_bundle(data_mat, work_root):
    """Materialize completed compact data for reference comparisons in a batch."""
    np, loadmat, _ = dependencies()
    data = loadmat(data_mat, simplify_cells=True)
    if int(data.get("format_version", 0)) != 2:
        raise ValueError("Unsupported compact MAT version.")
    root = Path(work_root).resolve()
    root.mkdir(parents=True, exist_ok=True)
    for name in TABLE_NAMES:
        write_rows(root / f"{name}.csv", columns_to_rows(data.get(name)))
    metadata = json.loads(str(data.get("metadata_json", "{}")))
    (root / "declared_manifest.json").write_text(
        json.dumps(
            metadata.get("declared_manifest", []),
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    for run in items(data.get("runs")):
        directory = root / "runs" / str(run["run_id"])
        directory.mkdir(parents=True, exist_ok=True)
        for field, filename in (
            ("config_json", "config.json"),
            ("summary_json", "summary.json"),
            ("build_info_json", "build_info.json"),
        ):
            text = str(run.get(field, "{}"))
            if text and text != "[]":
                (directory / filename).write_text(text, encoding="utf-8")
        write_rows(directory / "diagnostics.csv", columns_to_rows(run.get("diagnostics")))
        write_rows(directory / "inner_history.csv", columns_to_rows(run.get("inner_history")))
        x, y = np.asarray(run["x"]).reshape(-1), np.asarray(run["y"]).reshape(-1)
        initial = run.get("initial_condition", {})
        if isinstance(initial, dict) and "U0" in initial:
            write_field(
                directory / "initial.csv",
                x,
                y,
                {"u": np.asarray(initial["U0"])},
            )
        final = run.get("final_fields", {})
        if isinstance(final, dict) and "u" in final:
            write_field(directory / "final.csv", x, y, final)
        times = np.asarray(run.get("snapshot_times", [])).reshape(-1)
        snapshots = []
        config = json.loads(str(run.get("config_json", "{}")))
        parameters = config.get("parameters", config.get("actual_configuration", config))
        for index, time in enumerate(times):
            step = int(round(float(time) / float(parameters["tau"])))
            name = f"step_{step:09d}.csv"
            values = {}
            for mat_name, csv_name in (
                ("U", "u"),
                ("DeltaU", "delta_u"),
                ("energy_density", "energy_density"),
                ("slope_sq", "slope_sq"),
            ):
                if mat_name in run and np.asarray(run[mat_name]).size:
                    array = np.asarray(run[mat_name])
                    values[csv_name] = array[:, :, index] if array.ndim == 3 else array
            write_field(directory / "snapshots" / name, x, y, values)
            snapshots.append(dict(step=step, t=float(time), file=name))
        write_rows(directory / "snapshots" / "index.csv", snapshots)
        frozen = run.get("frozen_problem", {})
        if isinstance(frozen, dict):
            for field, filename in (
                ("optimization_initial_guess", "optimization_initial_guess.csv"),
                ("exact_solution", "exact_solution.csv"),
            ):
                if field in frozen:
                    write_field(directory / filename, x, y, {"u": np.asarray(frozen[field])})
    for initial in items(data.get("random_inputs")):
        directory = root / "inputs"
        directory.mkdir(exist_ok=True)
        filename = str(initial["filename"])
        if Path(filename).name != filename:
            raise ValueError("Invalid random-base filename in MAT data.")
        np.save(
            directory / filename,
            np.asarray(initial["values"]),
            allow_pickle=False,
        )
    return metadata


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    print(json.dumps(pack_existing(options.source, options.output), ensure_ascii=False))
