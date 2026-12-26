"""Check recorded E9/E10 runs without performing new time steps."""

import argparse
from hashlib import sha256
import math
import json
from pathlib import Path
import statistics
import struct
import sys

import numpy as np


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from run_solver_studies import GROUPS, read_csv, report  # noqa: E402


def read_target_history(path, count):
    values = {}
    with path.open("rb") as stream:
        stream.seek(79)
        while header := stream.read(12):
            step, when = struct.unpack("<id", header)
            fields = np.fromfile(stream, dtype="<f8", count=3*count).reshape(3, count)
            values[step] = (when, fields)
    return values


def independent_e9_residual(destination):
    params = report(destination / "results.txt")
    nx, ny = int(params["nx"]), int(params["ny"])
    _, (previous, older, forcing) = read_target_history(Path(params["replay"]), nx*ny)[2]
    assert np.count_nonzero(forcing) == 0
    shape = (nx, ny)  # Grid::periodic_index stores j contiguously.
    previous, older = previous.reshape(shape), older.reshape(shape)
    u = np.fromfile(destination / "final.bin", dtype="<f8").reshape(shape)
    hx, hy = float(params["lx"])/nx, float(params["ly"])/ny
    tau = float(params["final_time"])
    epsilon, sigma = float(params["epsilon"]), float(params["sigma"])
    if params["model"] == "SS":
        def stencil(field):
            return sum((2*field - np.roll(field, 1, axis) - np.roll(field, -1, axis)) / h**2
                       for axis, h in ((0, hx), (1, hy)))

        pairs = ((0, hx), (1, hy))
        lifts = [(np.roll(u, -1, axis)-u) / (math.sqrt(2)*h) for axis, h in pairs]
        lifts += [(u-np.roll(u, 1, axis)) / (math.sqrt(2)*h) for axis, h in pairs]
        slope_square = sum(component**2 for component in lifts)
        nonlinear = np.zeros_like(u)
        for index, (axis, h) in enumerate(pairs):
            outgoing = slope_square * lifts[index]
            incoming = slope_square * lifts[index+2]
            nonlinear += (np.roll(outgoing, 1, axis)-outgoing+incoming-np.roll(incoming, -1, axis)) / (
                math.sqrt(2)*h)
        residual = (1.5*u-2*previous+0.5*older)/tau + nonlinear
        residual += epsilon**2 * stencil(stencil(u)) - stencil(2*previous-older)
        residual += sigma*tau * stencil(stencil(u-previous))
    else:
        nu = (4*np.sin(np.pi*np.arange(nx)/nx)[:, None]**2/hx**2 +
              4*np.sin(np.pi*np.arange(ny)/ny)**2/hy**2)
        inverse = np.divide(1, nu, out=np.zeros_like(nu), where=nu != 0)
        eta = sigma*epsilon**2*tau
        residual_hat = np.fft.fft2(1.5*u-2*previous+.5*older) * inverse / tau
        residual_hat += np.fft.fft2(u) * (1-nu)**2
        residual_hat += np.fft.fft2(u**3-epsilon*(2*previous-older))
        residual_hat += eta*nu*np.fft.fft2(u-previous)
        residual_hat[0, 0] = 0
        residual = np.fft.ifft2(residual_hat).real
        assert abs(np.mean(residual)) < 1e-13
    return float(np.sqrt(hx*hy*np.sum(residual**2)))


def check_e9(root):
    cases = read_csv(root / "E9" / "E9_summary.csv")
    assert len(cases) == 30 and all(row["accepted"] == "1" for row in cases)
    assert len({row["tol_abs"] for row in cases}) == 1
    input_hashes = {}
    differences = []
    for case in cases:
        path = Path(case["run_directory"])
        tol = float(case["tol_abs"])
        history = read_csv(path / "absolute_history.csv")
        k = int(case["first_below_tolerance"])
        assert k == int(case["final_k"]) and len(history) == k+1
        assert [int(row["k"]) for row in history] == list(range(k+1))
        assert next(int(row["k"]) for row in history if float(row["grid_residual"]) <= tol) == k
        assert all(int(case[key]) == k+1 for key in ("verification_forward_fft", "verification_inverse_fft"))
        assert all(case[key] == read_csv(path / "time_history.csv")[0][direction]
                   for key, direction in (("solver_forward_fft", "forward_fft"), ("solver_inverse_fft", "inverse_fft")))
        independent = independent_e9_residual(path)
        assert independent <= tol, (path, independent, tol)
        differences.append(abs(independent-float(case["grid_residual"])))
        inputs = (sha256((path/"initial.bin").read_bytes()).hexdigest(),
                  json.loads((path/"command.json").read_text())["replay_sha256"])
        key = (case["model"], case["N"])
        assert inputs == input_hashes.setdefault(key, inputs)
    print(f"E9: 30 accepted, shared histories and FFT accounting verified. "
          f"Independent final grid residuals pass, max norm difference = {max(differences):.3g}.")


def check_e10(root):
    directory = root / "E10"
    raw = read_csv(directory / "E10_raw.csv")
    paired = read_csv(directory / "E10_paired.csv")
    assert len(raw) == len(paired) == 24
    assert all(row["status"] == "complete" for row in raw+paired)
    shared = {}
    for row in raw+paired:
        path = Path(row["run_directory"])
        cfg = report(path/"results.txt")
        steps = read_csv(path/"time_history.csv")
        sweeps = read_csv(path/"iteration_history.csv")
        assert len(steps) == (1 if row["paired_step"] else 100)
        assert all(float(step["R_h"]) <= 1e-8 and step["accepted"] == "1" for step in steps)
        assert sum(int(step["iterations"]) for step in steps) == int(row["iterations"])
        assert sum(int(step["forward_fft"])+int(step["inverse_fft"]) for step in steps) == int(row["fft"])
        cpu_time = sum(float(step["solve_cpu_seconds"]) for step in steps)
        assert cpu_time == float(row["solve_cpu_seconds"])
        assert math.isclose(cpu_time, float(cfg["solve_cpu_seconds"]), rel_tol=1e-12)
        counts_by_step = {}
        for update in sweeps:
            k = int(update["k"])
            if k == 0:
                continue
            counts_by_step[update["step"]] = k
            if k == 1:
                assert update["alpha"] == "1" and update["alpha_source"] == "initial"
            elif row["strategy"] != "SEARCH":
                assert float(update["alpha"]) == GROUPS["E10"]["strategies"][row["strategy"]]["fixed_alpha"]
                assert update["objective_evaluations"] == "0" and update["derivative_evaluations"] == "0"
            else:
                assert 0.1 <= float(update["alpha"]) <= 1.9
        assert all(counts_by_step.get(step["step"], 0) == int(step["iterations"]) for step in steps)
        if row["paired_step"]:
            key = (row["model"], row["paired_step"])
            guess = sha256((path/"initial.bin").read_bytes()).hexdigest()
            history = json.loads((path/"command.json").read_text())["replay_sha256"]
            assert cfg["cold"] == "true" and (guess, history) == shared.setdefault(key, (guess, history))
    for summary in read_csv(directory/"E10_cost.csv"):
        group = [row for row in raw if (row["model"],row["strategy"]) ==
                 (summary["model"],summary["strategy"])]
        assert len(group) == 3
        for quantity in ("iterations", "fft", "solve_seconds", "solve_cpu_seconds"):
            sample = [float(row[quantity]) for row in group]
            assert tuple(map(float,(summary[f"{quantity}_{which}"] for which in ("min","median","max")))) == (
                min(sample), statistics.median(sample), max(sample))
    print("E10: 24 full runs and 24 shared-history solves accepted. Sweep policies, FFT totals, "
          "CPU times and cost ranges fit the archives.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment", choices=("E9", "E10", "all"))
    parser.add_argument("--results", type=Path, default=Path(__file__).resolve().parents[1]/"results")
    args = parser.parse_args()
    if args.experiment in ("E9", "all"):
        check_e9(args.results)
    if args.experiment in ("E10", "all"):
        check_e10(args.results)


if __name__ == "__main__":
    main()
