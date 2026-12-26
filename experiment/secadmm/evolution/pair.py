"""Pair identical BDF2 problems with and without prediction on E15 physical trajectories."""
import argparse,csv,os,json,subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--exe",type=Path,default=ROOT/"build/extensionPair/paired_prediction.exe")
parser.add_argument("--in-dir",type=Path)
mode=parser.add_mutually_exclusive_group()
mode.add_argument("--normalized",action="store_true",default=True,
                  help="Use the maintained R_h test (default, 1e-8).")
mode.add_argument("--absolute",dest="normalized",action="store_false",
                  help="Use the original absolute grid threshold of 1e-6.")
parser.add_argument("--jobs",type=int,default=3)
parser.add_argument("--check",action="store_true")
opt=parser.parse_args()
if opt.in_dir is None:
    opt.in_dir=ROOT/("results/normalized/E15" if opt.normalized else "results/E15")
out=opt.in_dir/"paired"
out.mkdir(exist_ok=True)
sample=[2,10,50,100,200,250,300,400,500,600,700,750,800,900,1000]
def check(ok,detail):
    if not ok:
        raise ValueError(detail)
def compare(name):
    path=opt.in_dir/f"{name}_N256_S1000"
    case=json.loads((path/"record.json").read_text())
    check(case["exit"]==0,f"{name}: unfinished trajectory")
    cfg=case["args"]
    delta=1e-8 if opt.normalized else 1e-6
    check(cfg["absolute_tolerance"]==(0. if opt.normalized else delta)
          and not cfg["grid_normalized"] and cfg["tolerance"]==delta
          and cfg["method"]=="SECADMM" and cfg["role"]=="E15" and cfg["steps"]==1000,
          f"{name}: mismatched trajectory or stopping criterion")
    dst=out/f"{name}.csv"
    if not opt.check:
        cmd=[str(opt.exe),str(dst)]
        for key,value in cfg.items():
            cmd.extend((key,str(value).lower() if isinstance(value,bool) else str(value)))
        subprocess.run(cmd,check=True,env=dict(os.environ,OMP_NUM_THREADS=str(cfg["threads"]),
                       OMP_DYNAMIC="FALSE",OMP_WAIT_POLICY="PASSIVE"))
    # Separate the paired effect from any change in the outer solution.
    reference=np.fromfile(path/"data/final.bin",dtype="<f8")
    replay=np.fromfile(str(dst)+".bin",dtype="<f8")
    check(reference.size==replay.size==cfg["nx"]*cfg["ny"],f"{name}: field dimensions")
    diff=np.max(abs(reference-replay))
    check(np.isfinite(diff),f"{name}: nonfinite final field")
    with dst.open() as f: rows=list(csv.DictReader(f))
    check(len(rows)==2*len(sample),f"{name}: incomplete pairs")
    for j,a,b in zip(sample,rows[::2],rows[1::2]):
        check(a["with_prediction"]=="1" and b["with_prediction"]=="0"
              and int(a["step"])==int(b["step"])==j,f"{name}: unpaired step {j}")
        # Both solves use the same reference arrays. The parallel reduction
        # of their initial norms may differ by a few units in the last place.
        for key in (("initial","denominator") if opt.normalized else ("initial",)):
            check(np.isclose(float(a[key]),float(b[key]),rtol=8*np.finfo(float).eps,atol=0),
                  f"{name}: different {key} at step {j}")
        for r in (a,b):
            check(r["model"]==cfg["model"] and r["accepted"]=="1" and r["reason"]=="converged"
                  and 0<=float(r["final"])<=delta and
                  (int(r["iterations"])==0)==(float(r["initial"])<=delta),
                  f"{name}: invalid stopping record at step {j}")
            if opt.normalized:
                check(r["criterion"]=="R_h" and float(r["tolerance"])==delta and
                      1<=float(r["denominator"])<np.inf and 0<=float(r["initial"])<=1+1e-12,
                      f"{name}: inconsistent normalization at step {j}")
    for stage,lo,hi in [("early",2,100),("later",101,1000),("all",2,1000)]:
        part=[r for r in rows if lo<=int(r["step"])<=hi]
        k=[int(r["iterations"]) for r in part]
        yield dict(model=name,period=stage,problems=len(k)//2,predicted=sum(k[::2]),
                   zero_multiplier=sum(k[1::2]),better=sum(a<b for a,b in zip(k[::2],k[1::2])),
                   ties=sum(a==b for a,b in zip(k[::2],k[1::2])),replayed_final_linf=diff)
def run(name):
    result=list(compare(name))
    print(result[-1],flush=True)
    return result
with ThreadPoolExecutor(max_workers=opt.jobs) as pool:
    all_rows=sum(pool.map(run,["SS","NSS2","PFC"]),[])
with (out/"summary.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,list(all_rows[0]))
    w.writeheader()
    w.writerows(all_rows)
