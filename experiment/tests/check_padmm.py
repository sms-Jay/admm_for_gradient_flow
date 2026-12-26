"""Check PADMM with the supplied dense oracle and independent constrained Newton solves.

    python experiment/tests/check_padmm.py <phase_experiment> [--oracle file.json]

The default fixture is a lossless gzip copy of reference/pr_shift_oracle.json.
All evolution and checkpoint tests use temporary directories and one C++ thread.
"""

import argparse
import csv
import gzip
import json
from pathlib import Path
import struct
import subprocess
import tempfile

import numpy as np


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def check(name, actual, expected, tol=1e-10):
    a, b = np.asarray(actual), np.asarray(expected)
    require(a.shape == b.shape, f"{name} shape {a.shape} != {b.shape}")
    error = np.max(np.abs(a - b))
    limit = tol * max(1., np.max(np.abs(b)))
    require(np.isfinite(error) and error <= limit, f"{name} max error {error:g} > {limit:g}")
    return error


class DenseGrid:
    """Periodic differences on cell indices i*ny+j, with no Fourier transforms."""

    def __init__(self, case):
        self.name = case["model"]
        self.pfc = self.name == "PFC"
        self.nss = self.name.startswith("NSS")
        self.model = "NSS" if self.nss else self.name
        self.beta = case["beta"] or 1
        self.tau = case["tau"]
        self.epsilon = case["epsilon"]
        self.sigma = case["sigma"]
        self.nx, self.ny = case["nx"], case["ny"]
        self.lx, self.ly = case["Lx"], case["Ly"]
        self.n = self.nx * self.ny
        self.area = self.lx * self.ly / self.n
        eye = np.eye(self.n)
        ix, iy = np.eye(self.nx), np.eye(self.ny)
        dx = np.kron(np.roll(ix, -1, axis=0) - ix, iy) * (self.nx / self.lx)
        dy = np.kron(ix, np.roll(iy, -1, axis=0) - iy) * (self.ny / self.ly)
        K = dx.T @ dx + dy.T @ dy
        self.K = K
        if self.pfc:
            means = np.ones_like(eye) / self.n
            self.B, self.P = eye, eye - means
            self.T = np.linalg.solve(K + means, self.P) / self.tau
            self.A = (eye - K) @ (eye - K)
            self.C = self.epsilon * eye
            self.S = self.sigma * self.tau * self.epsilon**2 * K
        else:
            self.B = np.vstack((dx, -dx.T, dy, -dy.T)) / np.sqrt(2)
            self.P = eye
            self.T = eye / self.tau
            self.A = self.epsilon**2 * (K @ K)
            self.C = self.beta * K
            self.S = self.sigma * self.tau * self.beta**2 * (K @ K)

    def assemble(self, un, older=None):
        if older is None:
            return self.T + self.A, (self.T + self.C) @ un
        Q = 1.5 * self.T + self.A + self.S
        b = self.T @ (2 * un - .5 * older) + self.C @ (2 * un - older) + self.S @ un
        return Q, b

    def check_params(self, row, un, Q):
        # Q commutes with P. Use the smaller Gram matrix for ||G||.
        W = np.linalg.solve(np.linalg.cholesky(Q), self.P @ self.B.T)
        c = 1 / np.linalg.eigvalsh(W @ W.T)[-1]
        if self.nss:
            mu, L = self.beta - 1, self.beta + .125
        else:
            mu = 0.
            L = 3 * np.max(np.sum((self.B @ un).reshape(-1, self.n)**2, axis=0))
        rho = np.sqrt((c + mu) * (c + L))
        q = (np.sqrt(c + L) - np.sqrt(c + mu)) / (np.sqrt(c + L) + np.sqrt(c + mu))
        expected = dict(shift=c, mu=mu, L=L, rho=rho, s_lin=rho - c, t_prox=rho + c, q_est=q)
        for key, value in expected.items():
            check(f"{self.name} step {row['step']} {key}", float(row[key]), value)

    def gradient(self, v, jacobian=False):
        z = v.reshape(-1, self.n)
        r2 = np.sum(z**2, axis=0)
        factor = self.beta - 1 / (1 + r2) if self.nss else r2
        f = (factor * z).ravel()
        if not jacobian:
            return f
        # Each local Jacobian is factor*I + 2*factor'(r^2)*z*z^T.
        df = 1 / (1 + r2)**2 if self.nss else 1
        D = np.block([[np.diag((i == j) * factor + 2 * df * x * y)
                       for j, y in enumerate(z)] for i, x in enumerate(z)])
        return f, D

    def solve_linear(self, H, rhs, mass):
        if not self.pfc:
            return np.linalg.solve(H, rhs)
        ones = np.ones((self.n, 1))
        system = np.block([[H, ones], [ones.T, np.zeros((1, 1))]])
        return np.linalg.solve(system, np.r_[rhs, mass])[:-1]

    def newton(self, un, older):
        Q, b = self.assemble(un, older)
        u = un.copy()
        for _ in range(20):
            f, D = self.gradient(self.B @ u, jacobian=True)
            residual = Q @ u - b + self.B.T @ f
            if np.max(np.abs(self.P @ residual)) < 5e-13:
                check("Newton mean", u.mean(), un.mean(), 1e-13)
                return u
            H = Q + self.B.T @ D @ self.B
            u += self.solve_linear(H, -residual, un.sum() - u.sum())
        raise AssertionError(f"{self.name} dense Newton reference did not converge")

    def startup_residual(self, un, row, cold):
        """Predict the first BE sweep for zero or constitutive initial lambda."""
        Q, b = self.assemble(un)
        s, t = float(row["s_lin"]), float(row["t_prox"])
        x = self.B @ un
        # If lambda=f(x), the first proximal solution is exactly x.
        v = x
        if cold:
            radius = np.linalg.norm(x.reshape(-1, self.n), axis=0)
            lower, upper = np.zeros_like(radius), radius
            for _ in range(64):
                r = .5 * (lower + upper)
                a = self.beta - 1 / (1 + r**2) if self.nss else r**2
                smaller = (t + a) * r < t * radius
                lower, upper = np.where(smaller, r, lower), np.where(smaller, upper, r)
            v = (x.reshape(-1, self.n) * (t / (t + a))).ravel()
        rhs = b + self.B.T @ (s * v - self.gradient(v))
        u = self.solve_linear(Q + s * (self.B.T @ self.B), rhs, un.sum())
        r = self.P @ (Q @ u - b + self.B.T @ self.gradient(self.B @ u))
        initial = self.P @ (Q @ un - b + self.B.T @ self.gradient(x))
        return np.sqrt(self.area) * np.linalg.norm(r) / max(1., np.sqrt(self.area) * np.linalg.norm(initial))


def invoke(exe, options, stdin=None, reject=False):
    args = [str(exe)]
    for key, value in options.items():
        args.extend((f"--{key}", str(value)))
    proc = subprocess.run(args, input=stdin, capture_output=True, text=True, timeout=30)
    if reject:
        require(proc.returncode != 0 and "Checkpoint configuration mismatch" in proc.stderr,
                f"Wrong checkpoint rejection for {args}: {proc.stderr}")
    else:
        require(proc.returncode == 0, f"{args} failed\n{proc.stdout}\n{proc.stderr}")
    return proc.stdout


def forced_sweeps(exe, grid, older, un, lam):
    header = [grid.model, grid.nx, grid.ny, grid.lx, grid.ly, grid.epsilon,
              grid.tau, grid.beta, grid.sigma]
    stdin = " ".join(map(str, header)) + "\n" + " ".join(map(str, np.r_[older, un, lam])) + "\n"
    output = invoke(exe, {"padmm_oracle": "true"}, stdin)
    data = np.array(output.split(), dtype=float)
    n, m = un.size, lam.size
    width = 6 + 3 * m + 2 * n
    require(data.size == 2 * width and np.isfinite(data).all(),
            f"{grid.name} expected {2 * width} finite oracle values, got {data.size}")
    for row in data.reshape(2, width):
        fields = dict(zip(("c", "mu", "L", "s", "t"), row[:5]))
        start = 5
        for key, size in (("v", m), ("lambda_half", m), ("u", n),
                          ("lambda_new", m), ("residual", n)):
            fields[key] = row[start:start + size]
            start += size
        fields["norm_r"] = row[-1]
        yield fields


def check_oracle(exe, grid, case):
    un, older, lam = (np.asarray(case[key]) for key in ("u_n", "u_nm1", "lambda_init"))
    require(np.any(lam) and len(case["steps"]) == 2, "Expected nonzero multiplier and two sweeps")
    B, P = grid.B, grid.P
    Q, b = grid.assemble(un, older)
    G = B @ P @ np.linalg.solve(Q, P @ B.T)
    c = 1 / np.linalg.eigvalsh(G)[-1]
    check("inverse norm of G", c, case["c"])
    x, dw, worst = B @ un, None, 0.
    for k, row in enumerate(forced_sweeps(exe, grid, older, un, lam), 1):
        label = f"{grid.name} sweep {k}"
        reference = {**case, **case["steps"][k - 1]}
        for key, value in row.items():
            worst = max(worst, check(f"{label} {key}", value, reference[key]))
        s, t, v, u = (row[key] for key in ("s", "t", "v", "u"))
        half, lp, xp = row["lambda_half"], row["lambda_new"], B @ u
        check(label + " t-s", t - s, 2 * c)
        check(label + " f(v)", half, grid.gradient(v))
        check(label + " pointwise equation", half, lam + t * (x - v))
        check(label + " multiplier", lp, half + s * (xp - v))
        check(label + " linear stationarity", P @ (Q @ u - b + B.T @ lp), np.zeros_like(u))
        check(label + " mean", u.mean(), un.mean(), 1e-12)
        check(label + " projected gradient", row["residual"],
              P @ (Q @ u - b + B.T @ grid.gradient(xp)))
        check(label + " area norm", row["norm_r"], np.sqrt(grid.area) * np.linalg.norm(row["residual"]))
        next_dw = np.linalg.norm(t * xp + lp - (t * x + lam))
        if k == 2:
            # At k=0 the prescribed multiplier need not satisfy stationarity.
            I = np.eye(len(x))
            dz = (s + t) / t * (I + t * G) @ np.linalg.solve(I + s * G, v - x)
            check(label + " G identity", (xp - lp / t) - (x - lam / t), dz)
            if grid.nss:
                q = (row["L"] - row["mu"]) / (np.sqrt(c + row["L"]) + np.sqrt(c + row["mu"]))**2
                require(dw > 1e-10 and next_dw <= (q + 1e-10) * dw, label + " w contraction")
        x, lam, dw = xp, lp, next_dw
    print(f"{grid.name} oracle max error {worst:.3e}, stationarity and G identity passed")


def table(folder, name):
    with (folder / (name + ".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def check_resume(exe, grid, options, folder, fields):
    restart = folder.parent / "resumed"
    paused = dict(options, output=restart, stop_after=1)
    invoke(exe, paused)
    saved = (restart / "checkpoint.bin").read_bytes()
    require(saved[:7] == b"PFCHK02", "Missing accepted checkpoint")
    # PFCHK02 ends with component pairs (v,lambda), then a complex spectrum.
    n, m = grid.n, grid.B.shape[0] // grid.n
    tail = np.frombuffer(saved[-8 * (2 * m + 2) * n:], dtype="=f8")
    pairs = tail[:2 * m * n].reshape(m, 2, n)
    v, lam = pairs[:, 0].ravel(), pairs[:, 1].ravel()
    first = table(folder, "time_history")[0]
    check("saved primal", np.sqrt(grid.area) * np.linalg.norm(grid.B @ fields[1] - v),
          float(first["primal"]), 1e-12)
    check("saved dual", np.sqrt(grid.area) * np.linalg.norm(grid.gradient(v) - lam),
          float(first["dual"]), 1e-12)
    # Rebuild w with the new t and the accepted, unshifted BE multiplier.
    stage = next(forced_sweeps(exe, grid, fields[0], fields[1], lam))
    resume = dict(options, output=restart, resume="true")
    for change in (dict(method="ADMM", padmm_diagnostics="false"),
                   dict(epsilon=2 * grid.epsilon), dict(reuse_accepted="false")):
        invoke(exe, dict(resume, **change), reject=True)
    invoke(exe, resume)
    for name in ("fields.bin", "final.bin"):
        require((folder / name).read_bytes() == (restart / name).read_bytes(),
                f"{grid.name} resumed and uninterrupted {name} differ")
    for name, keys in (("e11_steps", ("step", "reused", "accepted")),
                       ("absolute_history", ("step", "k", "grid_residual", "accepted"))):
        direct, resumed = table(folder, name), table(restart, name)
        for key in keys:
            require([row[key] for row in direct] == [row[key] for row in resumed],
                    f"{grid.name} checkpoint mismatch in {name} {key}")
    first_bdf = next(row for row in table(restart, "absolute_history")
                     if row["step"] == "2" and row["k"] == "1")
    check("first resumed BDF2 sweep", float(first_bdf["grid_residual"]), stage["norm_r"])


def check_trajectory(exe, grid, folder):
    options = dict(study="E11", method="PADMM", model=grid.model, beta=grid.beta,
                   nx=grid.nx, ny=grid.ny, lx=grid.lx, ly=grid.ly, epsilon=grid.epsilon,
                   initial="pfc_smooth" if grid.pfc else "two_mode", mean=-.35 if grid.pfc else 0,
                   sigma=grid.sigma, order=2, steps=3, final_time=3 * grid.tau, history_step=1,
                   snapshots=f"{grid.tau},{2 * grid.tau}", max_iterations=160, threads=1,
                   absolute_tolerance=1e-11, cold="true", reuse_accepted="true",
                   padmm_diagnostics="true", output=folder)
    invoke(exe, options)
    raw = (folder / "fields.bin").read_bytes()
    require(struct.unpack_from("=7sii", raw) == (b"PFFLD01", grid.nx, grid.ny), "Bad field header")
    frames = np.frombuffer(raw, offset=15,
                           dtype=[("step", "=i4"), ("time", "=f8"), ("u", "=f8", grid.n)])
    check("snapshot steps", frames["step"], np.arange(4))
    fields = frames["u"]
    rows = table(folder, "e11_steps")
    diagnostics = table(folder, "e11_diagnostics")
    history = table(folder, "time_history")
    verified = table(folder, "absolute_history")
    require([r["reused"] for r in rows] == ["0", "1", "1"], f"{grid.name} cold/warm flags")
    first_r = float(table(folder, "iteration_history")[1]["R_h"])
    check("BE lambda=0", first_r, grid.startup_residual(fields[0], rows[0], cold=True))
    previous, older, worst = fields[0], None, 0.
    for k, row in enumerate(rows, 1):
        label = f"{grid.name} step {k}"
        require(row["accepted"] == "1" and int(row["second"]) == (k > 1), label + " acceptance")
        step = history[k - 1]
        sweeps = [r for r in verified if int(r["step"]) == k]
        require(int(step["searches"]) == 0 and int(step["ordinary_corrections"]) == 0,
                label + " triggered a line search or ADMM correction")
        require(int(row["solver_fft"]) + int(row["acceptance_fft"]) ==
                int(step["forward_fft"]) + int(step["inverse_fft"]), label + " FFT accounting")
        require(int(row["verification_fft"]) == int(sweeps[-1]["verification_forward_fft"]) +
                int(sweeps[-1]["verification_inverse_fft"]), label + " verification FFT accounting")
        first = next(int(r["k"]) for r in sweeps if float(r["grid_residual"]) <= 1e-11)
        require(first == int(row["first_below"]) <= int(step["iterations"]), label + " threshold")
        Q, b = grid.assemble(fields[k - 1], fields[k - 2] if k > 1 else None)
        grid.check_params(row, fields[k - 1], Q)
        reference = grid.newton(previous, older)
        worst = max(worst, check(label + " Newton solution", fields[k], reference, 1e-11))
        r = grid.P @ (Q @ fields[k] - b + grid.B.T @ grid.gradient(grid.B @ fields[k]))
        norm = np.sqrt(grid.area) * np.linalg.norm(r)
        check(label + " residual", norm, float(row["grid_residual"]), 1e-12)
        require(norm < 1.1e-11, label + " failed dense optimality check")
        check(label + " mean", fields[k].mean(), fields[0].mean(), 1e-12)
        trace = [d for d in diagnostics if int(d["step"]) == k]
        require(len(trace) == len(sweeps), label + " diagnostic rows")
        if grid.pfc:
            kr = np.sqrt(grid.area) * np.linalg.norm(grid.K @ r)
            check(label + " Kr", float(trace[-1]["grid_Kr"]), kr)
            check(label + " PDE residual", float(step["physical_residual"]), kr)
        if grid.nss:
            for before, after in zip(trace[1:], trace[2:]):
                delta = float(before["w_increment"])
                if delta > 1e-7:
                    ratio = float(after["w_ratio"])
                    check(label + " w ratio", ratio, float(after["w_increment"]) / delta)
                    require(0 <= ratio <= float(row["q_est"]) + 1e-7, label + " w contraction")
        older, previous = previous, reference
    check_resume(exe, grid, options, folder, fields)

    # A zero field must pass at k=0 and preserve eligible state across all steps.
    zero = dict(options, output=folder.parent / "zero", initial="constant", mean=0)
    invoke(exe, zero)
    require([r["iterations"] for r in table(zero["output"], "time_history")] == ["0"] * 3,
            f"{grid.name} zero field should take no iterations")
    require([r["reused"] for r in table(zero["output"], "e11_steps")] == ["0", "1", "1"],
            f"{grid.name} zero-step reuse")
    if not grid.nss:
        # Exercise actual s=0 solves including the excluded PFC constant mode.
        z = np.zeros(grid.n)
        for row in forced_sweeps(exe, grid, z, z, grid.B @ z):
            require(row["s"] == 0 and row["t"] > 0, "Invalid zero-field parameters")
            for key in ("u", "v", "lambda_half", "lambda_new", "residual", "norm_r"):
                require(np.all(row[key] == 0), f"{grid.name} zero sweep changed {key}")

    # Under the E2 policy state_tolerance governs reuse only.
    for threshold in (1e-8, 1e-30):
        out = folder.parent / f"gated_{threshold}"
        gated = dict(options, output=out, cold="false", reuse_accepted="false",
                     padmm_diagnostics="false",
                     tolerance=1e-10, absolute_tolerance=0, state_tolerance=threshold)
        invoke(exe, gated)
        history = table(out, "time_history")
        expected = ["0"] + [str(int(max(float(r["primal"]), float(r["dual"])) <= threshold))
                            for r in history[:-1]]
        gated_rows = table(out, "e11_steps")
        require([r["reused"] for r in gated_rows] == expected,
                f"{grid.name} E2 reuse gate {threshold}")
        first_r = float(table(out, "iteration_history")[1]["R_h"])
        check("BE lambda=f(Bu)", first_r, grid.startup_residual(fields[0], gated_rows[0], cold=False))
    print(f"{grid.name} BE+BDF2 max Newton error {worst:.3e}, warm starts and restart passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--oracle", type=Path,
                        default=Path(__file__).with_name("data") / "padmm_oracle.json.gz")
    args = parser.parse_args()
    opener = gzip.open if args.oracle.suffix == ".gz" else open
    with opener(args.oracle, "rt", encoding="utf-8") as stream:
        cases = json.load(stream)["cases"]
    require(sorted(case["model"] for case in cases) == ["NSS1", "NSS2", "PFC", "SS"],
            "Expected all four oracle cases")
    exe = args.executable.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="padmm_") as root:
        for case in cases:
            grid = DenseGrid(case)
            require((grid.nx, grid.ny) == (8, 6), "Expected 8 by 6 oracle grid")
            check_oracle(exe, grid, case)
            check_trajectory(exe, grid, Path(root) / grid.name / "direct")


if __name__ == "__main__":
    main()
