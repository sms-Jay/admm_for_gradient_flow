"""E16 MBE. Compare solvers on one shared BDF2 problem per model and grid."""
from pathlib import Path
import numpy as np
import math, os, csv, argparse, subprocess, json, hashlib
from statistics import median

ROOT=Path(__file__).resolve().parents[3]
BE_TOL,BDF2_TOL=1e-10,1e-8
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--build",type=Path,default=ROOT/"build/extensionMbe")
parser.add_argument("--out",type=Path,default=ROOT/"results/normalized/E16/mbe")
parser.add_argument("--threads",type=int,default=8)
parser.add_argument("--grids",type=int,nargs="+",default=[32,64,128])
parser.add_argument("--check",action="store_true")
opt=parser.parse_args()
methods=["ADMM","SecADMM","PSD"]
exe=opt.build/("mbe_frozen.exe" if os.name=="nt" else "mbe_frozen")
def save(file,rows):
    with file.open("w",newline="") as f:
        w=csv.DictWriter(f,list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def load(file):
    with file.open(newline="") as f:
        return list(csv.DictReader(f))

def residual(folder,model,n,method):
    def read(stem):
        return np.fromfile(folder/(stem+".bin"),dtype="<f8").reshape(n,n,n)
    u0,u1,u=map(read,["u0","u1",method])
    h=2*np.pi/n
    eps,tau,c=(.03,.01,1.) if model=="SS" else (.02,.004,2.)
    def K(field):
        return sum(2*field-np.roll(field,1,a)-np.roll(field,-1,a) for a in range(3))/h**2
    r=(1.5*u-2*u1+.5*u0)/tau + K(K(eps**2*u+.125*c*c*tau*(u-u1))) - c*K(2*u1-u0)
    slope2=np.zeros_like(u)
    for a in range(3):
        sq=(np.roll(u,-1,a)-u)**2/(2*h*h)
        slope2+=sq+np.roll(sq,1,a)
    df=slope2 if model=="SS" else c-1/(1+slope2)
    for a in range(3):
        v=(df+np.roll(df,-1,a))*(np.roll(u,-1,a)-u)/(2*h*h)
        r+=np.roll(v,1,a)-v
    return float(np.sqrt(np.sum(r*r)*h**3))

def measure():
    opt.out.mkdir(exist_ok=False,parents=True)
    (opt.out/"setup.json").write_text(json.dumps(dict(threads=opt.threads,grids=opt.grids,
        stopping="R_h = ||r_k||_h / max(1, ||r_0||_h)",be_tolerance=BE_TOL,
        bdf2_tolerance=BDF2_TOL,residual="physical array",repetitions=3,warmups_per_method=1,
        binary=hashlib.sha256(exe.read_bytes()).hexdigest()),indent=2))
    rows=[]
    for n in opt.grids:
        for m in ("SS","NSS2"):
            path=opt.out/f"{m}_{n}"
            env=dict(os.environ,OMP_DYNAMIC="FALSE",OMP_NUM_THREADS=str(opt.threads))
            cmd=[str(exe),m,str(n),str(opt.threads)]
            subprocess.run(cmd+["BE",str(path),"start"],check=True,env=env)
            for rep in range(4):
                off=max(rep-1,0)
                for method in methods[off:]+methods[:off]:
                    uid=method+"_"+str(rep)
                    raw=subprocess.check_output(cmd+[method,str(path),uid],text=True,env=env)
                    k,fft,t,mem,res,cert,initial,scale,normalized=raw.strip().split(",")
                    rows.append(dict(model=m,N=n,threads=opt.threads,method=method,repeat=rep,
                             iterations=k,fft=fft,seconds=t,peak_bytes=mem,grid=res,certificate=cert,
                             initial_norm=initial,denominator=scale,R_h=normalized))
                    save(opt.out/"runs.csv",rows)
                    print(m,n,uid,k,t,flush=True)

def check_trace(trace,r0,tolerance):
    scale=max(1.,r0)
    assert math.isclose(r0,float(trace[0]["grid"]),rel_tol=1e-12,abs_tol=1e-12)
    for i,v in enumerate(trace):
        norm=float(v["grid"])
        assert int(v["k"])==i and 0<=norm<math.inf
        assert math.isclose(float(v["R_h"]),norm/scale,rel_tol=1e-12,abs_tol=1e-20)
    assert all(float(v["R_h"])>tolerance for v in trace[:-1])
    assert float(trace[-1]["R_h"])<=tolerance

def verify():
    setup=json.loads((opt.out/"setup.json").read_text())
    assert setup.get("be_tolerance")==BE_TOL and setup.get("bdf2_tolerance")==BDF2_TOL
    rows=load(opt.out/"runs.csv")
    assert len(rows)==len(setup["grids"])*2*3*4
    summary=[]
    for n in setup["grids"]:
        for m in ("SS","NSS2"):
            path=opt.out/f"{m}_{n}"
            be=load(path/"BE.csv")
            check_trace(be,float(be[0]["grid"]),BE_TOL)
            r0=float((path/"initial_norm.txt").read_text())
            scale=max(1.,r0)
            assert math.isclose(residual(path,m,n,"u1"),r0,abs_tol=1e-9)
            order=[r["method"] for r in rows if r["model"]==m and int(r["N"])==n]
            assert order==methods*2+methods[1:]+methods[:1]+methods[2:]+methods[:2]
            for method in methods:
                sub=[r for r in rows if r["model"]==m and int(r["N"])==n and r["method"]==method]
                assert [int(r["repeat"]) for r in sub]==list(range(4))
                k=int(sub[0]["iterations"])
                for r in sub:
                    trace=load(path/(method+"_"+r["repeat"]+".csv"))
                    check_trace(trace,r0,BDF2_TOL)
                    assert len(trace)==k+1 and int(r["iterations"])==k
                    assert float(trace[-1]["grid"])==float(r["grid"])
                    assert float(trace[-1]["R_h"])==float(r["R_h"])
                    assert float(r["initial_norm"])==r0 and float(r["denominator"])==scale
                    assert int(r["fft"])==2*k+(k>0 and method!="PSD") and int(r["threads"])==setup["threads"]
                check=residual(path,m,n,method)
                assert abs(check-float(sub[1]["grid"]))<1e-9,(m,n,method,check)
                raw=sub[1:]
                t=[float(r["seconds"]) for r in raw]
                mem=[int(r["peak_bytes"])/2**20 for r in raw]
                summary.append(dict(model=m,N=n,M=n**3,threads=setup["threads"],method=method,iterations=k,
                    fft=raw[0]["fft"],seconds=median(t),seconds_min=min(t),seconds_max=max(t),
                    peak_MiB=median(mem),max_residual=max(float(r["grid"]) for r in raw),
                    first_numpy_residual=check,initial_norm=r0,denominator=scale,
                    max_R_h=max(float(r["R_h"]) for r in raw),first_numpy_R_h=check/scale,
                    ns_per_K_M_log2M=1e9*median(t)/(k*n**3*math.log2(n**3)) if k else ""))
    save(opt.out/"summary.csv",summary)
    print("Validated",len(summary),"three-dimensional MBE cases.")

if not __debug__:raise RuntimeError("Run without -O to enable all verification checks.")
if not opt.check:measure()
verify()
