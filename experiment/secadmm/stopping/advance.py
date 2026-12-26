"""Advance the smooth 100-step tolerance series with the maintained normalized test."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import datetime
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "secadmm/evolution"))
from run import plan as evolution_plan, verify

MODELS = ("SS", "NSS1", "NSS2", "PFC")
GRIDS = (64, 128, 256)
EXPONENTS = range(3, 9)
HISTORY_P = (4, 6, 8)
DEFAULT = ROOT / "results/normalized"


def cases(threads):
    """Keep the E13 role: it activates the per-step work and dissipation log."""
    for p in EXPONENTS:
        for key, args in evolution_plan("E13", threads, 100, 10.0**(-p), normalized=True):
            n = args["nx"]
            if n not in GRIDS or args["steps"] != 100:
                continue
            model = key.split("_")[0]
            yield f"{model}_N{n}_p{p}", args, key if p == 8 else None
            # Keep 100 levels even at the two smaller step sizes, unlike
            # the joint refinement study which holds physical time fixed.
            if model == "PFC" and p in HISTORY_P:
                for denominator in (16,32):
                    t = 100/denominator
                    cfg = dict(args, final_time=t, snapshots=f"0.0,{t}")
                    yield f"PFC_N{n}_p{p}_dt{denominator}", cfg, None


def record(path, args, digest):
    """Check the invocation, not only the name of a pre-existing directory."""
    obj = json.loads((path / "record.json").read_text())
    if obj["args"] != args or obj["binary"] != digest or "exit" not in obj:
        raise ValueError(f"Incompatible or unfinished measurement: {path}")
    return obj


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=ROOT/"build/extension/phase_experiment.exe")
    parser.add_argument("--results", type=Path, default=DEFAULT)
    parser.add_argument("--independent", action="store_true",
                        help="Run the 12 overlapping cases locally if E13 is unavailable")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--plan", action="store_true", help="List inputs and exit without opening the solver")
    opt = parser.parse_args()
    tasks = sorted(cases(opt.threads), key=lambda item: -item[1]["nx"])
    if opt.plan:
        for key, cfg, prior in tasks:
            print(key, cfg["tolerance"], cfg["final_time"]/100, prior or "new")
        return 0
    digest = hashlib.sha256(opt.exe.read_bytes()).hexdigest()
    base = opt.results/"stopping"
    def reuse(old_name):
        if old_name and not opt.independent:
            return opt.results/"E13"/old_name
        return None
    # Validate all shared trajectories before starting any new ones.
    for key, args, old_name in tasks:
        previous = reuse(old_name)
        if previous and record(previous, args, digest)["exit"] != 0:
            raise ValueError(f"Unaccepted source trajectory: {previous}")
    if base.exists() and not opt.resume:
        raise FileExistsError(base)
    base.mkdir(exist_ok=True, parents=True)

    def execute(item):
        key, args, old_name = item
        previous = reuse(old_name)
        case = previous or base/key
        if case.exists():
            if not previous and not opt.resume:
                raise FileExistsError(case)
            meta = record(case, args, digest)
            print(key, "retained", case.name, flush=True)
        else:
            case.mkdir()
            cmd = [str(opt.exe), "--id", key, "--output", str(case/"data")]
            for k, v in args.items():
                cmd += ["--"+k, str(v).lower() if isinstance(v, bool) else str(v)]
            env = dict(os.environ, OMP_DYNAMIC="FALSE", OMP_NUM_THREADS=str(opt.threads),
                       OMP_WAIT_POLICY="PASSIVE")
            meta = dict(args=args, binary=digest, timestamp=datetime.datetime.now().isoformat(),
                        command=cmd)
            rec = case/"record.json"
            rec.write_text(json.dumps(meta, indent=2))
            t = time.perf_counter()
            with (case/"console.txt").open("w") as log:
                ret = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT)
            meta.update(exit=ret.returncode, wall=time.perf_counter()-t)
            rec.write_text(json.dumps(meta, indent=2))
            print(key, meta["exit"], round(meta["wall"], 2), flush=True)
        if meta["exit"] == 0:
            verify(case/"data", args)
        return dict(case=key, path=case.relative_to(opt.results).as_posix(), from_E13=bool(previous),
                    exit=meta["exit"], sha256=digest, threads=opt.threads)

    with ThreadPoolExecutor(max_workers=opt.jobs) as workers:
        manifest = list(workers.map(execute, tasks))
    (base/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
    return int(any(r["exit"] for r in manifest))


if __name__ == "__main__":
    raise SystemExit(main())
