"""E14. Archive shared histories, then measure each fixed problem without updating it."""
from pathlib import Path
import argparse,csv,hashlib,os,shutil,subprocess,json,time
from concurrent.futures import ThreadPoolExecutor

here=Path(__file__).resolve().parents[2]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("stage",choices=["generate","compare"])
p.add_argument("--threads",type=int,default=4)
p.add_argument("--jobs",type=int,default=2)
p.add_argument("--out",type=Path,default=here/"results/normalized/E14")
p.add_argument("--source",type=Path,help="compare only: copy existing normalized trajectory inputs from this E14 archive")
p.add_argument("--exe",type=Path,default=here/"build/normalizedTol/fixed_tolerances.exe")
p.add_argument("--only",nargs="+",help="e.g. SS_64 PFC_128")
args=p.parse_args()
if args.source and (args.stage!="compare" or args.source.resolve()==args.out.resolve()):
    p.error("--source requires compare and a distinct output directory")
env=dict(os.environ,OMP_WAIT_POLICY="PASSIVE",OMP_DYNAMIC="FALSE",OMP_NUM_THREADS=str(args.threads))
def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
binary=digest(args.exe)
def check_source(path):
    initial=json.loads((path/"generate.json").read_text())
    if set(initial["fields"])!={"2.bin","50.bin","100.bin"}:
        raise ValueError(f"Unexpected fields in {path}")
    for f,hashval in initial["fields"].items():
        if digest(path/f)!=hashval:
            raise ValueError(f"History digest mismatch: {path/f}")
    with (path/"trajectory.csv").open(newline="") as stream:
        rows=list(csv.DictReader(stream))
    if ([int(r["step"]) for r in rows]!=list(range(1,101))
            or not all(0<=float(r["normalized_internal"])<=1e-8 for r in rows)):
        raise ValueError(f"Invalid source trajectory: {path}")
    return initial

def execute(case):
    path=args.out/case
    cmd=[str(args.exe),args.stage,*case.split("_"),str(args.threads),str(path)]
    if args.stage=="compare":
        src=args.source/case if args.source else path
        initial=check_source(src)
        if args.source:
            path.mkdir(parents=True,exist_ok=False)
            for f in ("generate.json","parameters.txt","trajectory.csv","ready",*initial["fields"]):
                shutil.copyfile(src/f,path/f)
        elif initial["binary"]!=binary:
            raise ValueError("Use --source and a new output directory to import an older binary's trajectory")
        # The driver also compares the full serialized generation parameters.
    tic=time.perf_counter()
    subprocess.run(cmd,env=env,check=True)
    dt=time.perf_counter()-tic
    fields={f.name:digest(f) for f in path.glob("*.bin")}
    if len(fields)!=3 or (args.stage=="compare" and initial["fields"]!=fields):
        raise ValueError(f"Unexpected history after {args.stage}: {path}")
    record=dict(command=cmd,binary=binary,fields=fields,wall=dt)
    if args.stage=="compare":
        record.update(criterion="R_h",tolerance=1e-10,history_binary=initial["binary"])
    (path/(args.stage+".json")).write_text(json.dumps(record,indent=2))
    print(case,args.stage,round(dt,2),flush=True)
cases=[f"{m}_{n}" for n in (512,256,128,64) for m in ("SS","NSS1","NSS2","PFC")]
if args.only:
    assert all(k in cases for k in args.only)
    cases=args.only
with ThreadPoolExecutor(max_workers=1 if args.stage=="compare" else args.jobs) as ex:
    list(ex.map(execute,cases))
