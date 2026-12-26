"""Reproduce the rotating-order cost experiment."""
from pathlib import Path
import argparse, csv, json, subprocess, time, os, hashlib, platform, datetime

CASES = json.loads(Path(__file__).with_name("cases.json").read_text())
METHODS = ["ADMM","SECADMM","PSD"]

def verify_run(path, record):
    """Accept complete solves and two-step warm-ups."""
    dest = path / "data"
    args = record["args"]
    def check(condition):
        if not condition:
            raise RuntimeError(f"Incomplete or unexpected result in {path}. Check console.txt.")

    fields = dict(line.split("=", 1) for line in (dest / "results.txt").read_text().splitlines()
                  if "=" in line)
    check(fields.get("id") == path.name)
    warmup = args.get("stop_after") == 2
    n = 2 if warmup else args["steps"]
    check(record["exit"] == 0 and (warmup or fields.get("status") == "complete"))
    for filename in ("time_history.csv", "e11_steps.csv", "profile.csv"):
        with (dest / filename).open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        check(len(rows) == n)
        for j, row in enumerate(rows, 1):
            check(int(row["step"]) == j)
            if filename != "profile.csv":
                check(row["accepted"] == "1")
    check((dest / "initial.bin").stat().st_size > 0)
    if not warmup:
        check((dest / "final.bin").stat().st_size > 0)

def run(case):
    name, args = case
    path = opt.out/name
    dest = path/"data"
    if (path/"record.json").exists():
        record=json.loads((path/"record.json").read_text())
        if not opt.resume or args!=record["args"] or binary!=record["binary"]:
            raise RuntimeError(f"Refusing to overwrite {path}")
        verify_run(path,record)
        return
    path.mkdir(parents=True,exist_ok=False)
    cmd = [str(opt.exe),"--id",name,"--role","paper_formal"]
    for key,val in args.items():
        cmd.extend(("--"+key, str(val).lower() if isinstance(val,bool) else str(val)))
    cmd.extend(("--output",str(dest)))
    env = os.environ.copy()
    env.update(OMP_DYNAMIC="FALSE",OMP_NUM_THREADS=str(args['threads']))
    meta = dict(args=args,binary=binary,host=platform.node(),system=platform.platform(),
                processor=platform.processor(),timestamp=datetime.datetime.now().isoformat())
    with (path/"console.txt").open("wb") as log:
        start=time.perf_counter()
        res=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT)
    meta.update(exit=res.returncode,wall=time.perf_counter()-start)
    (path/"record.json").write_text(json.dumps(meta,indent=2))
    print(name,res.returncode,round(meta["wall"],3),flush=True)
    verify_run(path,meta)

def timed():
    for i,model in enumerate(["PFC2","PFC1","NSS22","NSS21","SS2","SS1"]):
        src=CASES["timed"][model]
        for r in range(6):
            for j in range(3):
                method=METHODS[(i+j+max(r-1,0))%3]
                cfg=dict(src,method=method,regularity_safe=(src["regularity_safe"] and method=="SECADMM"))
                if r==0:
                    cfg.update(stop_after=2)
                yield f"{model}_{method}_{r}",cfg

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("suite",choices=("timed",))
    p.add_argument("exe",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--resume",action="store_true")
    p.add_argument("--smoke",action="store_true")
    opt=p.parse_args()
    opt.exe=opt.exe.resolve()
    binary=hashlib.sha256(opt.exe.read_bytes()).hexdigest()
    for case in timed():
        run(case)
        if opt.smoke:
            break
