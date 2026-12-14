"""Read-only audit of the NSS BE/BDF2 archives. No solver or batch runner is imported."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import struct

import numpy as np


E8 = "E8_NSS_mesh_uniform"
E9 = "E9_NSS_absolute_residual"
E9B = "E9b_NSS_beta1_contraction"
GRIDS = (32, 64, 128, 256, 512)
TIMES = (0.016, 0.004, 0.001)
EPS = np.finfo(float).eps


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def close(actual, expected, atol=0):
    assert math.isclose(float(actual), expected, rel_tol=3e-12, abs_tol=atol), (actual, expected, atol)


def symbol(n):
    axis = (2 * np.sin(np.pi * np.fft.fftfreq(n)) / (math.tau / n)) ** 2
    return axis[:, None] + axis


def residual(u, previous, older, tau, beta):
    """Rebuild all terms from physical fields with an independent FFT backend."""
    h = math.tau / len(u)
    nu = symbol(len(u))
    be = older is None
    eta = 0 if be else tau * beta**2 / 8
    q = (1 if be else 1.5) / tau + (0.02**2 + eta) * nu**2
    hist = previous if be else 2 * previous - older / 2
    explicit = previous if be else 2 * previous - older
    fft = np.fft.fft2
    rhs = fft(hist) / tau + beta * nu * fft(explicit) + eta * nu**2 * fft(previous)
    r = np.fft.ifft2(q * fft(u) - rhs).real

    # Row-major index i*N+j. The four lifted slopes already include 1/sqrt(2).
    slopes = []
    for axis in (0, 1):
        slopes.extend(((np.roll(u, -1, axis) - u) / (math.sqrt(2) * h),
                       (u - np.roll(u, 1, axis)) / (math.sqrt(2) * h)))
    factor = beta - 1 / (1 + sum(s*s for s in slopes))
    for axis in (0, 1):
        out, inc = (factor*s for s in slopes[2*axis:2*axis+2])
        r += (np.roll(out, 1, axis) - out + inc - np.roll(inc, -1, axis)) / (math.sqrt(2) * h)
    # The comparison allowance only covers differing FFT roundoff. The
    # independent E9/E9b threshold check below never uses this allowance.
    scale = h * np.sqrt(np.sum(u*u) + np.sum(previous*previous))
    return h * np.sqrt(np.sum(r*r)), 16 * EPS * q.max() * max(1, scale)


def fields(folder, n, t0, tau):
    values = [np.fromfile(folder / name, dtype="<f8").reshape(n, n)
              for name in ("initial.bin", "final.bin")]
    with (folder / "fields.bin").open("rb") as f:
        assert struct.unpack("<7sii", f.read(15)) == (b"PFFLD01", n, n)
        for k, u in enumerate(values):
            assert struct.unpack("<id", f.read(12)) == (k, t0+k*tau)
            assert f.read(8*n*n) == u.tobytes()
        assert not f.read(1)
    return values


def verify_replay(path, n, tau, beta, u0, u1):
    with path.open("rb") as stream:
        assert struct.unpack("<7s4i7d", stream.read(79)) == (
            b"PFRPLY2", n, n, 1, 2, math.tau, math.tau, tau, 0.02, beta, 0.125, 1)
        for k, u in enumerate((u0, u1), 1):
            assert struct.unpack("<id", stream.read(12)) == (k, k*tau)
            assert stream.read(8*n*n) == u.tobytes()
            assert stream.read(8*n*n) == u0.tobytes()
            assert stream.read(8*n*n) == bytes(8*n*n)
        assert not stream.read(1)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_solve(folder, n, tau, beta, method, study, history=None):
    be = history is None
    cfg = dict(line.split("=", 1) for line in (folder / "results.txt").read_text().splitlines()
               if "=" in line and not line.startswith("="))
    absolute = not be and study != E8
    rho = 1 if beta == 1 else math.sqrt(17/8)
    for name, val in dict(nx=n, ny=n, hx=math.tau/n, hy=math.tau/n, lx=math.tau, ly=math.tau,
                          order=2, steps=1, threads=4, mobility=1, beta=beta, rho=rho, sigma=0.125,
                          epsilon=0.02, final_time=tau, start_time=0 if be else tau,
                          history_step=1 if be else 2, max_iterations=160,
                          tolerance=1e-10 if be else 1e-8).items():
        close(cfg[name], val)
    assert float(cfg.get("absolute_tolerance", 0)) == (1e-6 if absolute else 0)
    for name, val in dict(model="NSS", method=method, initial="two_mode", source="none",
                          cold="true", full_state="false", boundary="periodic", study=study,
                          startup="backward_euler" if be else "continued_bdf2",
                          fft_backend="production_radix2_bluestein", status="complete").items():
        assert cfg[name] == val, (folder, name, cfg[name], val)
    final, = rows(folder / "time_history.csv")
    close(final["time"], tau if be else 2*tau)
    assert final["accepted"] == "1" and final["stop_reason"] == "converged"
    iterations = rows(folder / "iteration_history.csv")
    last = len(iterations)-1
    assert int(final["iterations"]) == last <= 160
    grid = rows(folder / "absolute_history.csv") if absolute else []
    if absolute:
        info, = rows(folder / "absolute_summary.csv")
        assert int(info["first_below_tolerance"]) == last and len(grid) == last+1
    if not be:
        assert len(history) == len(iterations)
        scale = max(1, float(grid[0]["maintained_residual"] if absolute else iterations[0]["residual_l2"]))
    for k, row in enumerate(iterations):
        assert int(row["k"]) == k
        # Assembly + initial FFT + initial gradient account for (5,2).
        # Each sweep adds (2,2). A normalized stop also rechecks both gradients.
        extra = 2 if k == last and not absolute else 0
        counts = (5+2*k+extra, 2+2*k+extra)
        assert (int(row["forward_fft"]), int(row["inverse_fft"])) == counts
        if method != "PSD":
            alpha = float(row["alpha"])
            assert 0.1 <= alpha <= 1.9 and (alpha == 1 or (method == "ADMM_J" and k > 1))
        if absolute:
            g = grid[k]
            assert int(g["k"]) == k
            assert (int(g["solver_forward_fft"]), int(g["solver_inverse_fft"])) == counts
            assert int(g["verification_forward_fft"]) == int(g["verification_inverse_fft"]) == k+1
            assert (float(g["grid_residual"]) <= 1e-6) == (k == last)
            close(row["R_h"], float(g["maintained_residual"])/max(1, float(grid[0]["maintained_residual"])))
        else:
            assert (float(row["R_h"]) <= float(cfg["tolerance"])) == (k == last)
        if not be:
            entry = history[k]
            close(entry["h"], math.tau/n)
            close(entry["beta"], beta)
            close(entry["rho"], rho)
            close(entry["normalization_scale"], scale)
            close(entry["normalized_residual"], float(row["R_h"]))
            close(entry["maintained_residual"], scale*float(row["R_h"]))
            close(entry["absolute_residual"], float(grid[k]["grid_residual"] if absolute else row["residual_l2"]))
            assert int(entry["iteration"]) == k and int(entry["FFT_count"]) == sum(counts)
            assert int(entry["verification_FFT_count"]) == (2*(k+1) if absolute else 0)
            assert entry["convergence_status"] == ("converged" if k == last else "running")
    assert (int(final["forward_fft"]), int(final["inverse_fft"])) == counts
    return iterations, final


def verify_dr(folder, n, tau, raw, summary, history):
    """Check both recorded increment norms. The archive does not store full z fields."""
    steps = [r for r in rows(folder / "dr_history.csv") if int(r["N"]) == n]
    stats, = [r for r in rows(folder / "dr_summary.csv") if int(r["N"]) == n]
    assert len(steps) == len(raw)-2 and math.isnan(float(raw[1]["D_previous"]))
    nu = symbol(n)
    exact = np.max(nu / (1.5 / tau + (0.02**2 + tau/8)*nu**2))
    kappas = (exact, math.sqrt(tau/(6*(0.02**2+tau/8))), math.sqrt(8/6))
    limits = dict(zip(("q_spectral", "q_sharp", "q_theory"),
                      (1-1/(1+9/8+kappa) for kappa in kappas)))
    d = np.array([float(r["D_previous"]) for r in raw[2:]])
    prox = np.array([float(r["D_previous_prox"]) for r in raw[2:]])
    err = np.array([float(r["identity_error"]) for r in raw[2:]])
    z = np.array([[float(r["z_before"]), float(r["z_after"])] for r in raw[2:]])
    assert np.array_equal(z[1:, 0], z[:-1, 1])
    floor = 100*EPS*np.maximum(1, z.max(axis=1))
    assert np.all((err >= 0) & (err <= floor)) and np.all(abs(d-prox) <= floor)
    flags = d <= floor
    ratios = np.divide(d[1:], d[:-1], out=np.full(len(d)-1, np.nan), where=d[:-1] > 0)
    valid = ~(flags[1:] | flags[:-1])
    for i, r in enumerate(steps):
        assert int(r["iteration"]) == i+1
        close(r["D_k"], d[i])
        close(r["D_k_prox"], prox[i])
        close(r["state_identity_error"], err[i])
        close(r["absolute_residual"], float(history[i+1]["absolute_residual"]))
        close(r["roundoff_threshold"], floor[i])
        close(r["normalized_residual"], float(raw[i+1]["R_h"]))
        assert int(r["D_roundoff_flag"]) == flags[i]
        assert int(r["roundoff_flag"]) == any(flags[i:i+2])
        assert int(r["valid_ratio"]) == (i < len(valid) and valid[i])
        if i < len(ratios) and d[i] > 0:
            close(r["q_step"], ratios[i])
        else:
            assert math.isnan(float(r["q_step"]))
        for name, limit in limits.items():
            close(r[name], limit)
    values = ratios[valid]
    for name, expected in dict(**limits, kappa_exact=exact, valid_pairs=len(values),
                               max_q_step=values.max(), mean_q_step=values.mean(),
                               last_q_step=values[-1], last_five_mean=values[-5:].mean(),
                               max_identity_error=err.max(), sweeps=len(raw)-1,
                               final_absolute_residual=float(summary["absolute_residual"])).items():
        close(stats[name], expected)
    for name, limit in limits.items():
        assert int(stats["exceeds_"+name]) == np.sum(values > limit) == 0, (n, name, values)
    print(f"N={n:3}  pairs={len(values)}  max={values.max():.10f}  "
          f"mean={values.mean():.10f}  q_spectral={limits['q_spectral']:.10f}  "
          f"max identity error={err.max():.3g}")
    return len(values)


def verify(root):
    histories = {}
    differences = {"BE": [], E8: [], E9: [], E9B: []}
    initial_errors, checked, pairs = [], [], 0
    for r in rows(root / "be_histories.csv"):
        n, tau, beta = int(r["N"]), float(r["dt"]), int(r["beta"])
        owner = E8 if beta == 2 else E9B
        path = root / r["replay"]
        assert path.relative_to(root).parts[:2] == (owner, "histories")
        _, final = verify_solve(path.parent, n, tau, beta, "ADMM", owner)
        close(r["normalized_residual"], float(final["R_h"]))
        assert int(r["sweeps"]) == int(final["iterations"])
        u0, u1 = fields(path.parent, n, 0, tau)
        x = (np.arange(n)+0.5)*math.tau/n
        initial = 0.1*(np.outer(np.sin(3*x), np.sin(2*x)) + np.outer(np.sin(5*x), np.sin(5*x)))
        np.testing.assert_allclose(u0, initial, atol=2e-15, rtol=0)
        digest = verify_replay(path, n, tau, beta, u0, u1)
        assert digest == r["replay_sha256"] and (beta, n, tau) not in histories
        first, _ = residual(u0, u0, None, tau, beta)
        last, allowance = residual(u1, u0, None, tau, beta)
        check = float(final["reconstruction_R_h"])*max(1, first)
        close(last, check, allowance)
        differences["BE"].append(abs(last-check))
        histories[beta, n, tau] = (u0, u1, digest)
    assert len(histories) == 20
    for n in GRIDS:
        a, b = (histories[beta, n, 0.004] for beta in (1, 2))
        assert np.array_equal(a[0], b[0]) and not np.array_equal(a[1], b[1]) and a[2] != b[2]

    for study in (E8, E9, E9B):
        beta = 1 if study == E9B else 2
        methods = ("ADMM", "ADMM-Search") if study == E8 else ("ADMM", "ADMM-Search", "PSD")
        expected = {(n, t, m) for n in GRIDS for t in (TIMES if study == E8 else [0.004])
                    for m in methods}
        curves = {key: [] for key in expected}
        for r in rows(root / study / "history.csv"):
            curves[int(r["N"]), float(r["dt"]), r["solver"]].append(r)
        for row in rows(root / study / "summary.csv"):
            n, tau, solver = int(row["N"]), float(row["dt"]), row["solver"]
            expected.remove((n, tau, solver))
            method = "ADMM_J" if solver == "ADMM-Search" else solver
            folder = root / study / "runs" / row["case_id"] / "repeat_1"
            history = curves[n, tau, solver]
            raw, final = verify_solve(folder, n, tau, beta, method, study, history)
            u0, u1, digest = histories[beta, n, tau]
            command = json.loads((folder / "command.json").read_text())
            assert digest == row["replay_sha256"] == command["replay_sha256"]
            guess, u2 = fields(folder, n, tau, tau)
            assert guess.tobytes() == u1.tobytes()
            first, tol0 = residual(guess, u1, u0, tau, beta)
            last, tol1 = residual(u2, u1, u0, tau, beta)
            close(first, float(row["initial_residual"]), tol0)
            initial_errors.append(abs(first-float(row["initial_residual"])))
            check = float(final["reconstruction_R_h"])*float(row["normalization_scale"])
            close(row["normalization_scale"], float(history[0]["normalization_scale"]))
            close(row["normalized_residual"], float(history[-1]["normalized_residual"]))
            close(row["absolute_residual"], float(history[-1]["absolute_residual"]))
            close(last, check, tol1)
            differences[study].append(abs(last-check))
            assert int(row["sweeps"]) == len(raw)-1 and row["convergence_status"] == "converged"
            assert int(row["FFT_count"]) == 4*(len(raw)-1) + (11 if study == E8 else 7)
            if study != E8:
                assert last <= 1e-6, (folder, last)
                close(row["absolute_residual"], check)
                assert int(row["verification_FFT_count"]) == 2*len(raw)
                checked.append(last)
            if study == E9B and method == "ADMM":
                pairs += verify_dr(root / study, n, tau, raw, row, history)
        assert not expected, expected
    print(f"Shared BE histories={len(histories)}, BDF2={len(initial_errors)}, valid DR ratios={pairs}")
    print(f"Max initial BDF2 norm difference={max(initial_errors):.3g}")
    for name, values in differences.items():
        print(f"{name}: {len(values)} solves, max final grid norm difference={max(values):.3g}")
    print(f"All {len(checked)} absolute grid checks pass. Largest independent residual={max(checked):.12g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled. Run Python without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path,
                        default=Path(__file__).resolve().parents[1] / "results/NSS_mesh")
    verify(parser.parse_args().results)
