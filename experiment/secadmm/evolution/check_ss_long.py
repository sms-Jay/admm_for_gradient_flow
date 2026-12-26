"""Audit the 512 x 512, 100,000-step SS run from saved arrays and logs.

The default test uses the maintained R_h history and writes E20/analysis_N512.
Use --grid 256 to check the previous normalized run or --grid 256 --absolute
for the absolute grid test. --self-test reads the 1000-step E15 SS archive
without writing any files. --check-only disables output for the long runs.
The independent stencil norm is an absolute diagnostic. A blank stencil
column means that the two preceding fields were not saved.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from summarize import ROOT, check, close, parse, save, stats


# First 512² little-endian field of the original SS coarsening problem.
# The preceding 27 bytes contain the stream header, dimensions, step and time.
SS_INITIAL_SHA256 = "71368c7a7f3810e3c52795bf13c50b632d204bf07687e2f4d30005fb732a7a6d"
SS_TIMES = (0, .01, .1, 1, 2.5, 5, 10, 25, 50, 100, 150, 200, 250, 300, 350,
            400, 450, 499.97, 499.98, 499.99, 500, 550, 600, 650, 700, 750,
            800, 850, 900, 950, 999.97, 999.98, 999.99, 1000)


def stencil(u, v, w, h, dt, eps, sigma):
    """Independent periodic SS gradient and energy terms. w=None denotes BE."""
    def K(x):
        return sum(2*x - np.roll(x, 1, d) - np.roll(x, -1, d) for d in (0, 1)) / h**2

    def dot(x, y):
        return h**2 * np.sum(x*y)

    # The two half-weighted one-sided slopes give the average of the
    # adjacent squared slope magnitudes at each edge.
    forward = [(np.roll(u, -1, d) - u)/h for d in (0, 1)]
    slope2 = sum((g*g + np.roll(g*g, 1, d))/2 for d, g in enumerate(forward))
    a = u-v
    Ka = K(a)
    r = a/dt + eps**2*K(K(u)) - K(v)
    for d, g in enumerate(forward):
        flux = (slope2 + np.roll(slope2, -1, d))*g/2
        r += (np.roll(flux, 1, d)-flux)/h
    diss = dot(a, a)/dt
    if w is not None:
        b = v-w
        z = a-b
        r += z/(2*dt) + sigma*dt*K(Ka) - K(b)
        diss += sigma*dt*dot(Ka, Ka) - dot(a, Ka)/2 + dot(z, z)/(4*dt) + dot(z, K(z))/2
    return dict(stencil_residual=np.sqrt(dot(r, r)), stencil_work=dot(r, a),
                stencil_dissipation=diss, modified_correction=dot(a, a)/(4*dt) + dot(a, Ka)/2)


def audit(path, short, normalized=False, *, grid=256):
    args = json.loads((path.parent/"record.json").read_text())["args"]
    check(grid == 256 or (grid == 512 and normalized and not short), "Invalid SS study")
    nsteps = 1000 if short else (100000 if grid == 512 else 50000)
    meta = dict(line.split("=", 1) for line in (path/"results.txt").read_text().splitlines()
                if "=" in line and not line.startswith("="))
    check(meta.get("status") == "complete", "Incomplete SS trajectory")
    stop = {"tolerance":1e-8} if normalized else {"absolute_tolerance":1e-6}
    if grid == 512:
        stop.update(max_iterations=20000)
    for key, expected in dict(role="E15", model="SS", initial="literature_random", seed=2026,
                              nx=grid, ny=grid, lx=12.8, ly=12.8, epsilon=.03, amplitude=.05,
                              sigma=.125, mobility=1, steps=nsteps, final_time=.01*nsteps,
                              regularity_safe=True, grid_normalized=False, **stop).items():
        actual = meta[key].lower() if isinstance(expected, (str, bool)) else float(meta[key])
        expected_meta = str(expected).lower() if isinstance(expected, (str, bool)) else expected
        check(args[key] == expected and actual == expected_meta, f"SS configuration: {key}")

    # Includes first crossings at every level, the physical and modified
    # energy balance with signed work, field energies, means and endpoints.
    summary, rows, frames = parse(path, "E15", normalized=normalized)
    check(summary["max_mean_drift"] <= 1e-11, "Mean drift exceeds audit threshold")
    with (path/"time_history.csv").open(newline="") as times:
        for row, t in zip(rows, csv.DictReader(times), strict=True):
            j, k = row["step"], row["K"]
            check(row["predictor_layers"] == (min(3, j-1) if k else 0), f"Prediction at {j}")
            # Normalized stopping verifies both the maintained and reconstructed
            # residuals once on acceptance. Absolute stopping checks every iterate.
            check(row["solver_fft"] == 4*k+6+(j == 1)
                  and row["acceptance_fft"] == (4 if normalized else 0)
                  and row["verification_fft"] == (0 if normalized else 2*(k+1)),
                  f"FFT totals at {j}")
            if normalized:
                check(int(t["forward_fft"]) == 2*k+6+(j == 1)
                      and int(t["inverse_fft"]) == 2*k+4, f"Directional FFT counts at {j}")
                close(float(t["physical_residual"]), row["grid_residual"], f"SS equation at {j}", 1e-10)
            row["rms_slope"] = float(t["S"])
            check(np.isfinite(row["rms_slope"]) and np.isfinite(row["roughness"]), f"Fields at {j}")
    if not normalized:
        with (path/"time_history.csv").open(newline="") as times, \
             (path/"absolute_summary.csv").open(newline="") as accepted:
            for row, t, a in zip(rows, csv.DictReader(times), csv.DictReader(accepted), strict=True):
                j, k = row["step"], row["K"]
                check(int(a["step"]) == j and int(a["first_below_tolerance"]) == int(a["final_k"]) == k
                      and a["accepted"] == "1" and float(a["absolute_tolerance"]) == summary["delta"]
                      and float(a["grid_residual"]) == row["grid_residual"], f"Stopping at {j}")
                check(int(a["solver_forward_fft"]) == int(t["forward_fft"])
                      and int(a["solver_inverse_fft"]) == int(t["inverse_fft"])
                      and int(a["verification_forward_fft"]) == int(a["verification_inverse_fft"]) == k+1,
                      f"FFT counts at {j}")
    # A second consecutive zero BDF2 step removes the last nonzero increment.
    for a, b in zip(rows[1:], rows[2:]):
        if a["K"] == b["K"] == 0:
            check(summary["last_active"] < a["step"], "Unexpected restart after two zero steps")
            break

    dt, h = summary["tau"], summary["lx"]/summary["N"]
    times = [float(x) for x in args["snapshots"].split(",")]
    if grid == 512:
        check(tuple(times) == SS_TIMES, "Unexpected SS 512 snapshot schedule")
    check(len(times) == len(frames) == (6 if short else (len(SS_TIMES) if grid==512 else 24)),
          "Missing or extra snapshots")
    close([f["time"] for f in frames], times, "saved times")
    saved = {f["step"] for f in frames}
    fields = {}
    with (path/"fields.bin").open("rb") as stream:
        for f in frames:
            j = f["step"]
            stream.seek(f["offset"])
            u = np.fromfile(stream, "<f8", summary["N"]**2).reshape(summary["N"], -1)
            if grid == 512 and j == 0:
                digest = hashlib.sha256(u.tobytes(order="C")).hexdigest()
                check(f["offset"] == 27 and digest == SS_INITIAL_SHA256,
                      "SS initial field differs from the reference 512 x 512 grid")
                summary["initial_sha256"] = digest
            # Only the preceding two layers can enter a BDF2 stencil.
            fields = {i: field for i,field in fields.items() if i>=j-2}
            fields[j] = u
            W = np.std(u)
            S = np.sqrt(sum(np.mean(((np.roll(u, -1, d)-u)/h)**2) for d in (0, 1)))
            f.update(roughness=W, rms_slope=S, grid_residual="", stencil_residual="", stencil_within_delta="",
                     stencil_work="", stencil_dissipation="", modified_correction="")
            if normalized:
                del f["stencil_within_delta"]  # the stopping threshold applies to R_h only
                f.update(R_h="", reconstruction_R_h="", maintained_residual="")
            if j:
                row = rows[j-1]
                close([W, S], [row["roughness"], row["rms_slope"]], f"Roughness and slope at {j}")
                f["grid_residual"] = row["grid_residual"]
                if normalized:
                    f.update({key: row[key] for key in ("R_h","reconstruction_R_h","maintained_residual")})
            if j == 1 or (j-1 in fields and j-2 in fields):
                f.update(stencil(u, fields[j-1], fields.get(j-2), h, dt, args["epsilon"], args["sigma"]))
                if not normalized:
                    f["stencil_within_delta"] = int(f["stencil_residual"] <= summary["delta"])
                close(f["stencil_residual"], row["grid_residual"], f"Stencil residual at {j}", 1e-10)
                close([f["stencil_work"], f["stencil_dissipation"], f["energy"]+f["modified_correction"]],
                      [row["work"], row["dissipation"], row["modified_energy"]], f"Balance at {j}", 2e-11)
    if not short:
        check(all(j-i in saved for j in (nsteps//2,nsteps) for i in range(4)), "Missing BDF2 histories")

    summary.update(K_sum=sum(r["K"] for r in rows), zero_tail=nsteps-summary["last_active"],
                   roughness_final=frames[-1]["roughness"], rms_slope_final=frames[-1]["rms_slope"])
    blocks = []
    for start in range(0, nsteps, 100):
        batch = rows[start:start+100]
        info = stats(batch)
        if info["zero_longest"]:
            info["zero_start"] += start
            info["zero_end"] += start
        last = batch[-1]
        blocks.append(dict(step_first=start+1, step_last=last["step"], time=last["time"],
                           K_running_max=last["K_running_max"], K_sum=sum(r["K"] for r in batch),
                           energy=last["energy"], modified_energy=last["modified_energy"],
                           roughness=last["roughness"], rms_slope=last["rms_slope"], **info))
    return summary, blocks, frames


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, help="Parent directory of the requested SS run")
    parser.add_argument("--grid", type=int, choices=(256,512), help="Grid size (default 512)")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true", help="Check the short E15 SS run without writing")
    parser.add_argument("--check-only", action="store_true", help="Read and verify without writing")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--normalized", action="store_true", help="Use R_h <= 1e-8 (default for E20)")
    mode.add_argument("--absolute", action="store_true", help="Use the older 256 x 256 absolute grid test")
    cli = parser.parse_args()
    if cli.out and (cli.self_test or cli.check_only):
        parser.error("Read-only checks cannot be combined with --out.")
    grid = cli.grid or (256 if cli.self_test or cli.absolute else 512)
    if grid==512 and (cli.self_test or cli.absolute):
        parser.error("Only the normalized long run is defined on the 512 x 512 grid.")
    normalized = cli.normalized or not (cli.self_test or cli.absolute)
    if cli.self_test:
        root = cli.root or ROOT / ("normalized/E15" if normalized else "E15")
        run = "SS_N256_S1000"
    else:
        root = cli.root or ROOT / "E20"
        run = "SS_N512_S100000" if grid==512 else "SS_N256_S50000"
        if normalized:
            run += "_normalized"
    summary, blocks, frames = audit(root/run/"data", cli.self_test, normalized, grid=grid)
    if not (cli.self_test or cli.check_only):
        subdir = "analysis_N512" if grid==512 else ("analysis_normalized" if normalized else "analysis")
        out = cli.out or root/subdir
        save(out/"summary.csv", [summary])
        save(out/"blocks.csv", blocks)
        save(out/"frames.csv", frames)
    print(run, "blocks", len(blocks), "frames", len(frames))
    if normalized:
        print("Maintained max R_h", summary["max_R_h"], "tolerance", summary["delta"])
    print(" ".join(f"{k}={summary[k]}" for k in ("K_sum", "K_max", "K_avg", "zero_count", "zero_longest",
                                               "zero_tail", "total_fft", "max_grid_residual", "max_mean_drift")))
    for frame in frames:
        if frame["stencil_residual"] != "":
            print("Independent stencil", frame["step"], frame["stencil_residual"], "logged", frame["grid_residual"])
