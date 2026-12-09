"""Check the 3D growth CLI and restart with a small non-cubic periodic grid."""

import argparse
import csv
import math
from pathlib import Path
import struct
import subprocess


CENTERS = ((17, 17, 12), (35, 35, 26))
ANGLES = (0, math.pi / 8)
INNER, OUTER = 4, 7
FINAL_STEP, HISTORY_STEP = 7, 3
FRAMES = (0, 1, 3, 4, 5, FINAL_STEP)


def read_axes(run_dir, shape, lengths):
    coordinates = []
    for axis, count, length in zip("xyz", shape, lengths):
        lines = (run_dir / f"grid_{axis}.csv").read_text().splitlines()
        assert lines[0] == axis
        values = [float(value) for value in lines[1:]]
        assert len(values) == count
        assert all(abs(value - (i + 0.5) * length / count) < 1e-13
                   for i, value in enumerate(values))
        coordinates.append(values)
    return coordinates


def verify_fields(run_dir, data):
    header = struct.Struct("<7s3i3d")
    magic, nx, ny, nz, lx, ly, lz = header.unpack_from(data)
    assert magic == b"PFC3FD1"
    shape, lengths = (nx, ny, nz), (lx, ly, lz)
    assert shape == (30, 24, 20) and lengths == (60, 48, 40)
    x, y, z = read_axes(run_dir, shape, lengths)
    stride = 12 + 8 * nx * ny * nz
    assert len(data) == header.size + len(FRAMES) * stride
    for i, step in enumerate(FRAMES):
        assert struct.unpack_from("<id", data, header.size + i * stride) == (step, step / 2)
    initial = struct.unpack_from(f"<{nx * ny * nz}d", data, header.size + 12)
    expected = []
    support = [0, 0]
    orientation_witness = 0
    for actual, (xi, yi, zi) in zip(initial, ((a, b, c) for a in x for b in y for c in z)):
        value = -0.35
        touched = False
        for i, (center, theta) in enumerate(zip(CENTERS, ANGLES)):
            dx, dy, dz = [p - c for p, c in zip((xi, yi, zi), center)]
            radius = math.hypot(dx, dy, dz)
            if radius >= OUTER:
                continue
            touched = True
            support[i] += 1
            t = max(0, (radius-INNER)/(OUTER-INNER))
            window = 1 - 10*t**3 + 15*t**4 - 6*t**5
            azimuth, radial_xy = math.atan2(dy, dx), math.hypot(dx, dy)
            local_x = radial_xy * math.cos(azimuth-theta)
            local_y = radial_xy * math.sin(azimuth-theta)
            cx, cy, cz = [math.cos(v/math.sqrt(2)) for v in (local_x, local_y, dz)]
            value += window * (cx*cy + cx*cz + cy*cz)
            if i == 1 and radius < INNER:
                ux, uy = [math.cos(v/math.sqrt(2)) for v in (dx, dy)]
                unrotated = -0.35 + ux*uy + ux*cz + uy*cz
                orientation_witness = max(orientation_witness, abs(actual-unrotated))
        if not touched:
            assert actual == -0.35
        expected.append(value)
    assert min(support) > 100 and orientation_witness > 0.1
    assert max(abs(u - v) for u, v in zip(initial, expected)) < 8e-15
    initial_mean = math.fsum(expected) / len(expected)
    report = dict(line.split("=", 1) for line in (run_dir / "results.txt").read_text().splitlines()
                  if "=" in line)
    assert report["benchmark_section"] == "4.3.2" and report["benchmark_relation"] == "adapted"
    assert abs(initial_mean - float(report["actual_initial_mean"])) < 1e-14
    assert abs(initial_mean - (-0.35)) > 1e-10
    for i in range(1, len(FRAMES)):
        values = struct.unpack_from(f"<{len(initial)}d", data, header.size + i * stride + 12)
        assert abs(math.fsum(values) / len(values) - initial_mean) < 1e-12
    return header.size, stride


def verify_diagnostics(run_dir):
    with (run_dir / "diagnostics.csv").open(newline="") as f:
        entries = list(csv.DictReader(f))
    assert [int(row["step"]) for row in entries] == list(range(FINAL_STEP + 1))
    assert all(row["accepted"] == "1" for row in entries)
    assert [int(row["time_order"]) for row in entries] == [0, 1] + [2] * (FINAL_STEP - 1)
    assert [int(row["startup_step"]) for row in entries] == [0, 1] + [0] * (FINAL_STEP - 1)
    assert max(abs(float(row["mass_drift"])) for row in entries) < 1e-7
    assert all(0 <= float(row["R_h"]) <= 1e-8 for row in entries[1:])
    assert all(int(row["fft_count"]) > 0 for row in entries[1:])
    modified = [float(row["modified_energy"]) for row in entries]
    # The BDF2 dissipation applies after the BE startup.
    assert all(a >= b - 1e-9 for a, b in zip(modified[1:], modified[2:]))
    return entries


def verify_residual_history(run_dir, diagnostics):
    with (run_dir / "inner_history.csv").open(newline="") as f:
        entries = list(csv.DictReader(f))
    step = diagnostics[HISTORY_STEP]
    iterations = int(step["iterations"])
    assert iterations >= 2
    assert [int(row["k"]) for row in entries] == list(range(iterations + 1))
    assert all(int(row["step"]) == HISTORY_STEP and float(row["time"]) == HISTORY_STEP / 2
               for row in entries)
    assert all(math.isfinite(float(row["R_h"])) and 0 <= float(row["R_h"])
               for row in entries)
    assert [int(row["accepted"]) for row in entries] == [0] * iterations + [1]
    assert entries[-1]["R_h"] == step["R_h"]
    assert float(entries[-1]["R_h"]) <= float(entries[-1]["tolerance"])
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("output", type=Path, help="a new validation directory")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    config = Path(__file__).resolve().parents[1] / "configs" / "pfc_growth" / "3d.cfg"
    coordinates = [",".join(str(value) for value in center) for center in CENTERS]
    common = [str(args.exe.resolve()), "--config", str(config),
              "--nx", "30", "--ny", "24", "--nz", "20",
              "--lx", "60", "--ly", "48", "--lz", "40", "--num_threads", "4",
              "--bcc_center_1", coordinates[0], "--bcc_center_2", coordinates[1],
              "--bcc_inner_radius", str(INNER), "--bcc_outer_radius", str(OUTER),
              "--T", str(FINAL_STEP / 2),
              "--snapshot_times", ",".join(str(step / 2) for step in FRAMES),
              "--residual_history_time", str(HISTORY_STEP / 2)]
    continuous, resumed = (args.output / name for name in ("continuous", "resumed"))
    subprocess.run([*common, "--output", str(continuous)], check=True)
    subprocess.run([*common, "--output", str(resumed), "--stop_after", "2"], check=True)
    data = (continuous / "fields.bin").read_bytes()
    header, stride = verify_fields(continuous, data)
    full_rows = verify_diagnostics(continuous)
    full_history = verify_residual_history(continuous, full_rows)
    fields = resumed / "fields.bin"
    assert fields.read_bytes() == data[:header + 2 * stride]
    # Emulate a killed process that wrote ahead of its durable checkpoint.
    with fields.open("ab") as f:
        f.write(data[header + 2 * stride:header + 3 * stride + 13])
    rows = (continuous / "diagnostics.csv").read_text().splitlines(keepends=True)
    with (resumed / "diagnostics.csv").open("a") as f:
        f.write(rows[HISTORY_STEP + 1] + "4,")
    history_lines = (continuous / "inner_history.csv").read_text().splitlines(keepends=True)
    with (resumed / "inner_history.csv").open("a") as f:
        f.write(history_lines[1] + "3,")
    subprocess.run([*common, "--output", str(resumed), "--resume", "true"], check=True)
    assert data == fields.read_bytes(), "Restarted trajectory differs from continuous run"
    restart_rows = verify_diagnostics(resumed)
    assert full_history == verify_residual_history(resumed, restart_rows)
    for a, b in zip(full_rows, restart_rows):
        for key in ("step", "iterations", "energy", "modified_energy", "R_h", "mass_drift"):
            assert a[key] == b[key], f"Restart changed {key} at step {a['step']}"
    without_history = args.output / "without_history"
    subprocess.run([*common, "--output", str(without_history), "--residual_history_time", "0"],
                   check=True)
    assert (without_history / "fields.bin").read_bytes() == data
    assert not (without_history / "inner_history.csv").exists()
    assert [row["fft_count"] for row in verify_diagnostics(without_history)] == [
        row["fft_count"] for row in full_rows
    ]
    print("Six BCC snapshots, mass, energy, residual diagnostics and restart verified.")


if __name__ == "__main__":
    main()
