"""Independent dense finite differences, per-sweep audit, restart and guard checks."""
import os
for k in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[k]="1"
from pathlib import Path
import sys, subprocess, tempfile
import numpy as np
from check_padmm import DenseGrid, table, invoke

exe=Path(sys.argv[1]).resolve()

def frames(out,size):
    return np.frombuffer((out/"fields.bin").read_bytes(),offset=15,
        dtype=[("k","=i4"),("t","=f8"),("u","=f8",size)])["u"]

def close(a,b,eps=2e-10):
    np.testing.assert_allclose(a,b,rtol=eps,atol=eps)

def verify(g,p,fields):
    logs=table(p,"iteration_history")
    ver=table(p,"absolute_history")
    prof=table(p,"profile")
    checks=table(p,"time_history")
    B=g.B
    if not g.pfc:
        close(B.T@B,g.K)
    for j in range(1,len(fields)):
        states=[(row,rr) for row,rr in zip(logs,ver) if int(row["step"])==j]
        un=fields[j-1]
        older=fields[j-2] if j>1 else None
        Q,b=g.assemble(un,older)
        W=np.linalg.solve(np.linalg.cholesky(Q),g.P@B.T)
        c=1/np.linalg.eigvalsh(W@W.T)[-1]
        u=un.copy()
        x=B@u
        mu,L=(g.beta-1,g.beta+.125) if g.nss else (0.,3*np.max(np.sum(x.reshape(-1,g.n)**2,axis=0)))
        s=np.sqrt((c+mu)*(c+L))-c
        v=x.copy()
        lam=np.zeros_like(x)
        z=B@(3*un-3*older+fields[j-3]) if j>2 else B@(2*un-older) if j>1 else None
        for k,(row,rr) in enumerate(states):
            if k:
                t=s+2*c
                if k==1 and z is not None:
                    lam=g.gradient(z)+t*(z-x)
                w=t*x+lam
                r=np.linalg.norm(w.reshape(-1,g.n),axis=0)
                lo=np.zeros_like(r)
                hi=r/t
                for _ in range(65):
                    mid=(lo+hi)/2
                    phi=g.beta-1/(1+mid**2) if g.nss else mid**2
                    mask=(t+phi)*mid>r
                    hi=np.where(mask,mid,hi)
                    lo=np.where(mask,lo,mid)
                vn=(w.reshape(-1,g.n)*((lo+hi)/2/np.where(r==0,1,r))).ravel()
                close(t*vn+g.gradient(vn),w)
                if k==1 and z is not None: close(vn,z)
                a=vn-v
                den=a@a
                raw=(a@(g.gradient(vn)-g.gradient(v)))/den if den>1e-26*len(v) else s
                close(float(row["c"]),c)
                close(float(row["t"])-float(row["s_old"]),2*c)
                assert float(row["t"])-float(row["s"])>=c-1e-12
                s=np.clip(raw,mu,min(L,s+c))
                close(float(row["s"]),s,5e-5 if den<1e-16 else 2e-7)
                v=vn
                y=s*v-g.gradient(v)
                u=g.solve_linear(Q+s*B.T@B,b+B.T@y,un.sum())
                x=B@u
                lam=g.gradient(v)+s*(x-v)
                close(lam,s*x-y)
                close(g.P@(Q@u-b+B.T@lam),np.zeros(g.n))
            err=g.P@(Q@u-b+B.T@g.gradient(x))
            close(float(rr["grid_residual"]),np.linalg.norm(err)*np.sqrt(g.area),5e-10)
        close(fields[j],u)
        close(fields[j],g.newton(un,older),2e-9)
        if g.pfc: close(fields[j].mean(),fields[0].mean(),1e-13)
        assert int(prof[j-1]["linear_fft"])==2*(len(states)-1)
        assert int(prof[j-1]["prox_calls"])==len(states)-1-int(j>1)
        assert int(checks[j-1]["accepted"]) and float(checks[j-1]["certificate"])<1e-10

def run(root):
    for m,beta in (("SS",1),("NSS1",1),("NSS2",2),("PFC",1)):
        g=DenseGrid(dict(model=m,beta=beta,nx=8,ny=6,Lx=2*np.pi,Ly=2*np.pi,
                         sigma=.125,tau=.125 if m=="PFC" else .01,epsilon=.35 if m=="PFC" else .03))
        opts=dict(study="E12",model=g.model,initial="pfc_smooth" if g.pfc else "two_mode",
                  beta=beta,mean=-.35 if g.pfc else 0,epsilon=g.epsilon,nx=g.nx,ny=g.ny,
                  steps=4,final_time=4*g.tau,snapshots=",".join(str(i*g.tau) for i in range(5)),
                  order=2,absolute_tolerance=1e-9,max_iterations=160,threads=1,cold="true")
        def calc(key,method="SECADMM",**kwargs):
            p=root/(m+key)
            invoke(exe,dict(opts,method=method,output=p,**kwargs))
            return p
        opt=calc("opt")
        verify(g,opt,frames(opt,g.n))
        for variant in ("cardano","normalized","cold_newton","precompute"):
            close(frames(calc(variant,sec_variant=variant),g.n),frames(opt,g.n))
        calc("split",stop_after=2)
        split=calc("split",resume="true")
        close(frames(split,g.n),frames(opt,g.n),0)
        assert [r["predictor_layers"] for r in table(split,"iteration_history") if r["k"]=="1"]==["0","2","3","3"]
        zero=calc("zero",initial="constant")
        for p in table(zero,"profile"):
            assert all(int(p[key])==0 for key in ("prox_calls","predictions","secants","linear_solves"))
        failed=root/(m+"failed")
        args=dict(opts,output=failed,method="SECADMM",max_iterations=1,absolute_tolerance=1e-15)
        proc=subprocess.run([str(exe),*[a for k,v in args.items() for a in ("--"+k,str(v))]],capture_output=True)
        assert proc.returncode==2 and table(failed,"time_history")[0]["accepted"]=="0"
        print(m,"dense, startup, secants, zero, restart and failure OK")
    for m in ("SS","PFC"):
        args=dict(opts,model=m,nx=64,ny=64,initial="pfc_smooth" if m=="PFC" else "two_mode",
                  epsilon=.35 if m=="PFC" else .03,final_time=.5 if m=="PFC" else .04,
                  absolute_tolerance=1e-6,method="SECADMM")
        vals=[]
        for th in (1,4):
            p=root/(m+"threads"+str(th))
            invoke(exe,dict(args,threads=th,output=p))
            vals.append(frames(p,4096)[-1])
        close(*vals)
    print("thread agreement OK")

if __name__=="__main__":
    with tempfile.TemporaryDirectory() as folder:
        run(Path(folder))

