"""Audit frozen problems and extract normalized stopping histories without a solve."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from itertools import product
import json
from math import exp, isclose, isfinite, log
from pathlib import Path
from statistics import linear_regression, mean, median

import numpy as np


MODELS = ("SS", "NSS1", "NSS2", "PFC")
METHODS = ("ADMM", "SecADMM", "PSD")
GRIDS = (64, 128, 256, 512)
STEPS = (2, 50, 100)
EXPONENTS = tuple(range(2, 11))
LIMIT = 160
TARGET = 1e-10
DEFAULT = Path(__file__).resolve().parents[2] / "results" / "normalized" / "E14"


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def export(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def regression(x, y):
    """Least squares with an intercept. A constant response has no fitted rate."""
    if len(x) < 3 or min(y) == max(y):
        return None, None
    slope, intercept = linear_regression(x, y)
    avg = mean(y)
    err = sum((yi - (slope * xi + intercept)) ** 2 for xi, yi in zip(x, y))
    return slope, 1 - err / sum((yi - avg) ** 2 for yi in y)


def fit(rows, hits):
    """Do not skip individual increases or select a window by its regression score."""
    tail = [r["R_h"] for r in rows[-6:]]
    stable = (len(tail) == 6 and all(isfinite(x) for x in tail)
              and min(tail) > 0 and max(tail) <= 2 * min(tail))
    cutoff = max(TARGET, 10 * median(tail)) if stable else TARGET
    usable = []
    why = "history_end"
    for r in rows[1:]:
        a, b = r["R_h"], r["grid"] / r["scale"]
        if not (isfinite(a) and isfinite(b)):
            why = "nonfinite"
            break
        if a <= cutoff:
            why = "below_floor_margin" if cutoff > TARGET else "strict_target"
            break
        if abs(a - b) > .1 * a:
            why = "representation_mismatch"
            break
        usable.append(r)
    slope, r2 = None, None
    if len(usable) < 3:
        reason = "too_few_points"
    elif usable[0]["R_h"] < 10 * usable[-1]["R_h"]:
        reason = "less_than_one_decade"
    else:
        slope, r2 = regression([r["k"] for r in usable], [log(r["R_h"]) for r in usable])
        reason = "fitted" if slope is not None and slope < 0 else "no_net_decay"
    valid = [h for h in hits if h["k"] is not None and 1 <= h["k"] <= len(usable)]
    per_decade, k_r2 = regression([h["exponent"] for h in valid], [h["k"] for h in valid])
    return dict(stable_tail=int(stable), tail_R_h_median=median(tail) if stable else None,
                margin=cutoff, first_k=1 if usable else None, last_k=len(usable) or None,
                points=len(usable), cutoff_reason=why, fit_status=reason,
                q_obs=exp(slope) if reason == "fitted" else None, residual_R2=r2,
                min_exponent=valid[0]["exponent"] if valid else None,
                max_exponent=valid[-1]["exponent"] if valid else None,
                iteration_points=len(valid), iterations_per_decade=per_decade, iteration_R2=k_r2)


def first_hits(rows, stop_reason):
    """All nine first crossings refer to the solver's normalized series, including k=0."""
    final = rows[-1]
    for p in EXPONENTS:
        delta = 10 ** -p
        hit = next((r for r in rows if isfinite(r["R_h"]) and r["R_h"] <= delta), None)
        if hit is None:
            status = "failure"
            reason = stop_reason
        else:
            status, reason = "reached", ""
        h = hit or {}
        yield dict(exponent=p, delta=delta, status=status, reason=reason,
                   k=h.get("k"), R_h_hit=h.get("R_h"), grid_hit=h.get("grid"), internal_hit=h.get("internal"),
                   solver_fft=h.get("solver_fft"), check_fft=h.get("check_fft"),
                   solver_seconds=h.get("solver_seconds"), check_seconds=h.get("check_seconds"),
                   total_fft=h.get("total_fft"), total_seconds=h.get("total_seconds"),
                   last_k=final["k"], stop_reason=stop_reason, final_grid=final["grid"],
                   final_R_h=final["R_h"], final_internal=final["internal"], scale=final["scale"],
                   min_grid=min(r["grid"] for r in rows), final_fft=final["total_fft"],
                   final_seconds=final["total_seconds"])


def parse(raw):
    solver_fft = int(raw["fft_forward"]) + int(raw["fft_inverse"])
    check_fft = int(raw["check_forward"]) + int(raw["check_inverse"])
    elapsed, verification = float(raw["seconds_to_test"]), float(raw["check_seconds"])
    return dict(k=int(raw["k"]), R_h=float(raw["R_h"]), scale=float(raw["scale"]),
                grid=float(raw["grid"]), internal=float(raw["internal"]),
                solver_fft=solver_fft, check_fft=check_fft, total_fft=solver_fft+check_fft,
                solver_seconds=elapsed, check_seconds=verification, total_seconds=elapsed+verification,
                accepted=int(raw["accepted"]))


def initial_check(directory, model, n, step, initial):
    """Independent k=0 check using periodic stencils. Stabilization cancels at u=u^n."""
    path = directory / f"{step}.bin"
    raw = path.read_bytes()
    fields = np.frombuffer(raw, dtype="=f8").reshape(3, n, n)
    check(np.isfinite(fields).all(), f"Invalid frozen fields at {path}")
    u, v = fields[:2]
    h = 2*np.pi/n
    if step == 2:
        x = (np.arange(n)[:, None]+.5)*h
        y = x.T
        u0 = (-.35+.1*np.cos(x)*np.cos(y) if model == "PFC" else
              .1*(np.sin(3*x)*np.sin(2*y)+np.sin(5*x)*np.sin(5*y)))
        check(np.max(np.abs(v-u0)) < 1e-14, f"Initial samples differ at {path}")
    if model == "PFC":
        check(np.max(np.abs(fields.mean(axis=(1, 2))+.35)) < 1e-11, f"Mean drift at {path}")

    def K(w):
        return sum((w-np.roll(w, shift, axis)) / h**2
                   for axis in (0, 1) for shift in (-1, 1))

    if model == "PFC":
        # Only the mean-zero inverse uses a transform.
        modes = (2*np.sin(np.pi*np.arange(n)/n) / h)**2
        nu = modes[:, None] + modes[None, :]
        inv = np.divide(1, nu, out=np.zeros_like(nu), where=nu > 0)
        drift = .5 * np.fft.ifft2(np.fft.fft2(v-u)*inv).real / .125
        r = drift + u - 2*K(u) + K(K(u)) + u**3 - .35*(2*u-v)
        r -= r.mean()
    else:
        tau, eps, beta = (.01, .03, 1) if model == "SS" else (.004, .02, int(model[-1]))
        r = .5*(v-u)/tau + eps**2*K(K(u)) - beta*K(2*u-v)
        face = [(np.roll(u, -1, a)-u)/h for a in (0, 1)]
        norm2 = .5*sum(d**2 + np.roll(d, 1, a)**2 for a, d in enumerate(face))
        weight = norm2 if model == "SS" else beta - 1/(1+norm2)
        for a, d in enumerate(face):
            flux = .5*d*(weight + np.roll(weight, -1, a))
            r += (np.roll(flux, 1, a)-flux)/h
    reference = h*np.sqrt(np.sum(r**2))
    return dict(model=model, N=n, step=step, history_sha256=sha256(raw).hexdigest(),
                common_initial_grid=initial, stencil_initial_grid=reference,
                difference=abs(reference-initial))


def load(directory, model, n, checks):
    groups = defaultdict(list)
    source = directory / f"{model}_{n}" / "iteration_history.csv"
    records = []
    for name in ("generate", "compare"):
        record = source.with_name(name + ".json")
        if record.is_file():
            records.append(json.loads(record.read_text(encoding="utf-8")))
    if records:
        check(len(records) == 2 and records[0]["fields"] == records[1]["fields"]
              and records[0]["binary"] == records[1]["history_binary"]
              and records[1]["criterion"] == "R_h" and records[1]["tolerance"] == TARGET,
              f"History provenance or criterion mismatch in {source.parent}.")
    trajectory = read(source.with_name("trajectory.csv"))
    check([int(t["step"]) for t in trajectory] == list(range(1, 101)) and
          all(0 <= float(t["normalized_internal"]) <= 1.e-8 for t in trajectory),
          f"Incomplete or unconverged source trajectory in {source.parent}.")
    metadata = {}
    for meta in read(source.with_name("solves.csv")):
        key = int(meta["step"]), meta["solver"]
        check(meta["model"] == model and int(meta["N"]) == n and key not in metadata,
              f"Unexpected solve metadata beside {source}.")
        metadata[key] = meta
    for raw in read(source):
        check(raw["model"] == model and int(raw["N"]) == n, f"Unexpected case in {source}.")
        check(float(raw["tolerance"]) == TARGET, f"Unexpected terminal tolerance in {source}.")
        groups[int(raw["step"]), raw["solver"]].append(parse(raw))
    check(set(groups) == set(metadata) == set(product(STEPS, METHODS)),
          f"Missing or unexpected histories in {source}.")
    for step in STEPS:
        r0 = groups[step, "SecADMM"][0]["grid"]
        checks.append(initial_check(source.parent, model, n, step, r0))
        if records:
            check(checks[-1]["history_sha256"] == records[0]["fields"][f"{step}.bin"],
                  f"Frozen fields changed in {source.parent}.")
        for method in METHODS:
            series = groups[step, method]
            ident = dict(model=model, N=n, step=step, solver=method)
            meta = metadata[step, method]
            result = float(meta["grid"])
            check((meta["reason"] == "converged") == bool(series[-1]["accepted"]),
                  f"Inconsistent terminal status at {ident}.")
            check(int(meta["k"]) == len(series)-1 and
                  (isclose(float(meta["R_h"]), series[-1]["R_h"], rel_tol=1e-13)
                   or (not isfinite(float(meta["R_h"])) and not isfinite(series[-1]["R_h"]))) and
                  # The grid diagnostic is recomputed on acceptance. Its two
                  # reductions can differ near zero. Neither decides the hit.
                  (isclose(result, series[-1]["grid"], rel_tol=1e-13, abs_tol=1e-20)
                   or (not isfinite(result) and not isfinite(series[-1]["grid"]))),
                  f"Final iteration disagrees with solves.csv at {ident}.")
            check(isclose(series[0]["grid"], r0, rel_tol=1e-11, abs_tol=1e-15),
                  f"Unequal initial grid residuals at {ident}.")
            scale = max(1., series[0]["internal"])
            check(len(series) <= LIMIT + 1, f"Iteration limit exceeded at {ident}.")
            for k, r in enumerate(series):
                final = k == len(series)-1
                where = f"{ident}, k={k}"
                check(r["k"] == k, f"Gap or duplicate at {where}")
                check(all((isfinite(r[key]) and r[key] >= 0)
                          or (final and not isfinite(r[key])) for key in ("grid", "internal", "R_h")),
                      f"Invalid residual at {where}")
                check(isclose(r["scale"],scale,rel_tol=1e-12) and
                      (isclose(r["R_h"],r["internal"]/scale,rel_tol=1e-12)
                       or (final and not isfinite(r["R_h"]) and not isfinite(r["internal"]))),
                      f"Wrong normalization at {where}")
                check(not r["accepted"] or (final and r["R_h"] <= TARGET), f"Acceptance at {where}")
                check(r["check_fft"] == 2*(k+1), f"Wrong grid verification count at {where}")
                check(r["solver_fft"] == 7 + 4*k, f"Wrong solver FFT count at {where}")
                for key in ("solver_fft", "solver_seconds", "check_seconds"):
                    lower = series[k-1][key] if k else 0
                    check(isfinite(r[key]) and r[key] >= lower, f"Invalid {key} at {where}")
            yield ident, series, meta["reason"]


def aggregate(hits):
    """Match problems first, then sum costs. Never charge a cap as a success."""
    all_costs = []
    for model in (*MODELS, "All"):
        for exponent in EXPONENTS:
            pool = [h for h in hits if h["exponent"] == exponent
                    and model in ("All", h["model"])]
            if not pool:
                continue
            cases = defaultdict(list)
            for h in pool:
                cases[h["model"], h["N"], h["step"]].append(h)
            matched = [h for group in cases.values() if all(h["status"] == "reached" for h in group)
                       for h in group]
            for method in METHODS:
                own = [h for h in pool if h["solver"] == method]
                selected = [h for h in matched if h["solver"] == method]
                totals = {key: sum(h[key] for h in selected) if selected else None for key in
                          ("k", "solver_fft", "check_fft", "total_fft", "solver_seconds",
                           "check_seconds", "total_seconds")}
                all_costs.append(dict(model=model, exponent=exponent, solver=method, cases=len(cases),
                                      reached=sum(h["status"] == "reached" for h in own),
                                      matched_cases=len(selected),
                                      matched_at_initial_guess=sum(h["k"] == 0 for h in selected),
                                      **totals))
    return all_costs


def mesh_trends(hits):
    groups = defaultdict(dict)
    for row in hits:
        key = row["model"], row["step"], row["solver"], row["exponent"]
        groups[key][row["N"]] = row
    for (model, j, method, power), by_mesh in groups.items():
        counts = {f"N{n}": h["k"] if h["k"] is not None else "failure"
                  for n, h in sorted(by_mesh.items())}
        valid = [k for k in counts.values() if k != "failure"]
        yield dict(model=model, step=j, solver=method, exponent=power, **counts, reached=len(valid),
                   spread_if_all_reached=max(valid)-min(valid) if len(valid)==len(by_mesh) else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=DEFAULT)
    parser.add_argument("--smoke", action="store_true", help="check SS at N=64 only")
    args = parser.parse_args()
    cases = [("SS", 64)] if args.smoke else product(MODELS, GRIDS)
    histories, hits, fits, checks = [], [], [], []
    for model, n in cases:
        for ident, rows, stop_reason in load(args.directory, model, n, checks):
            crossings = list(first_hits(rows, stop_reason))
            check(len(crossings) == 9, f"Missing tolerance at {ident}")
            history_fit = fit(rows, crossings)
            fits.append(dict(ident, **history_fit))
            hits.extend(dict(ident, **h) for h in crossings)
            histories.extend(dict(ident, **r) for r in rows)
    out = args.directory / "summary"
    out.mkdir(exist_ok=True)
    export(out / "histories.csv", histories)
    export(out / "first_hits.csv", hits)
    export(out / "rates.csv", fits)
    export(out / "matched_costs.csv", aggregate(hits))
    export(out / "grid_trends.csv", list(mesh_trends(hits)))
    export(out / "initial_checks.csv", checks)
    print(len(fits), "histories,", len(histories), "observations,", len(hits), "thresholds.")
    print("First hits:", Counter(h["status"] for h in hits))
    print("Rate fits:", Counter(r["fit_status"] for r in fits))
    print("Maximum k=0 residual norm difference vs independent stencil:",
          max(r["difference"] for r in checks))
    print("Files written to", out)


if __name__ == "__main__":
    main()
