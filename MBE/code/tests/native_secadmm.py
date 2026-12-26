"""Small native CLI checks after building all four MBE targets in build/secadmm_release."""
import csv
import os
from pathlib import Path
import subprocess
from uuid import uuid4


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def execute(command, *extra):
    result = subprocess.run([*command, *extra], capture_output=True, text=True)
    check(result.returncode == 0, f"{command} {extra}\n{result.stdout}\n{result.stderr}")


def main():
    root = Path(__file__).resolve().parents[1]
    for dim in (2, 3):
        for order in (1, 2):
            build = root / f"{dim}d_order{order}" / "build" / "secadmm_release"
            binary = build / (f"mbe{dim}d" + ("_order2" if order == 2 else "") +
                              (".exe" if os.name == "nt" else ""))
            check(binary.is_file(), f"Build {binary} first.")
            out = build / ("native_" + uuid4().hex[:10])
            out.mkdir()
            for method in ("PADMM", "SECADMM"):
                common = [binary, "--method", method, "--model", "NSS", "--beta", "1",
                          "--nx", "8", "--ny", "8", "--num_threads", "1",
                          "--tau", "0.002", "--T", "0.010"]
                if dim == 3:
                    common.extend(["--nz", "8"])
                folder = out / method
                if order == 2:
                    common.extend(["--initial_condition", "uniform_random", "--snapshot_every", "1"])
                    continuous = out / (method + "_continuous")
                    execute(common, "--output", continuous)
                    execute(common, "--output", folder, "--stop_after", "3")
                    execute(common, "--output", folder, "--resume", "true")
                    for name in ("fields.bin", "checkpoint.bin"):
                        check((continuous / name).read_bytes() == (folder / name).read_bytes(),
                              f"Restart diverged in {method} {name}.")
                else:
                    execute(common, "--output", folder)
                    if dim == 2:
                        folder = folder / "run_000001"
                with (folder / "diagnostics.csv").open(newline="") as file:
                    rows = list(csv.DictReader(file))
                check([int(r["step"]) for r in rows] == list(range(6)), f"Bad steps in {folder}.")
                for r in rows[1:]:
                    check(r["accepted"] in ("1", "true") and
                          float(r["pde_scaled_norm"]) <= float(r["pde_tolerance"]),
                          f"Unaccepted state in {folder}.")
                print(f"{dim}D order {order} {method} passed", folder)


if __name__ == "__main__":
    main()
