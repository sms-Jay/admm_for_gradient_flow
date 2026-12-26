"""Independent dense operator check (unit mobility); no executable or FFT required."""
import math
import numpy as np
from check_padmm import DenseGrid

def trial(model):
    nss=model.startswith("NSS")
    g=DenseGrid(dict(model=model,beta=2 if model=="NSS2" else 1,nx=6,ny=5,
                     Lx=2*np.pi,Ly=2*np.pi,sigma=1/8,tau=.125 if model=="PFC" else .01,
                     epsilon=.35 if model=="PFC" else .03))
    x,y=np.meshgrid((np.arange(g.nx)+.5)*g.lx/g.nx,(np.arange(g.ny)+.5)*g.ly/g.ny,indexing="ij")
    target=(.18*np.cos(x)*np.cos(2*y)+.05*np.sin(2*x)-.28*g.pfc).ravel()
    init=target+.1*(np.sin(2*x)*np.sin(y)).ravel()
    Q,_=g.assemble(init,target)
    B=g.B
    star=B@target
    c=1/np.linalg.eigvalsh(B@np.linalg.solve(Q,g.P@B.T))[-1]
    b=Q@target+B.T@g.gradient(star)
    norm=lambda u: np.linalg.norm(u)*math.sqrt(g.area)
    peak=lambda u:np.max(np.sum(u.reshape(-1,g.n)**2,axis=0))
    x=B@init
    m,Lp=(g.beta-1,g.beta+.125) if nss else (0.,3*peak(x))
    s=(c*(m+Lp)+m*Lp)/(np.sqrt((c+m)*(c+Lp))+c)
    mult=.3*g.gradient(x)
    v=x.copy()
    L=max(Lp,3*peak(star)) if not nss else Lp
    history=[]
    for k in range(16):
        t=s+2*c
        w=t*x+mult
        r=np.linalg.norm(w.reshape(-1,g.n),axis=0)
        lo=np.zeros(g.n)
        hi=r/t
        for _ in range(65):
            vec=(hi+lo)/2
            val=(g.beta-1/(1+vec**2)) if nss else vec**2
            choose=vec*(t+val)>r
            lo=np.where(choose,lo,vec)
            hi=np.where(choose,vec,hi)
        nv=(w.reshape(-1,g.n)*(vec/np.where(r>0,r,1))).ravel()
        if not nss:L=max(L,3*peak(nv))
        a=nv-v
        num=a@(g.gradient(nv)-g.gradient(v))
        den=a@a
        new_s=np.clip(num/den,m,min(Lp,s+c)) if den>len(a)*1e-26 else s
        v=nv
        Y=new_s*v-g.gradient(v)
        u=g.solve_linear(Q+new_s*B.T@B,b+B.T@Y,target.sum())
        x=B@u
        mult=new_s*x-Y
        E=Y-(new_s*star-g.gradient(star))
        assert norm(g.P@(Q@u-b+B.T@mult))<2e-12
        history.append((t,new_s,norm(E)))
        s=new_s
    D=L-m
    A=2*(c+m)
    zeta=(D+max(0,D-c))/2
    H=lambda a:a/(A+max(0,a-c))
    theta=H(D)
    omega2=theta*max(H(zeta),D/(A+zeta))
    qs=[]
    for j,(t,s,err) in enumerate(history):
        q=max((s-m)/(t+m),(L-s)/(t+L))
        assert q<=theta+1e-13
        if j:
            assert err <= q*history[j-1][2]+2e-13
            assert q*qs[-1] <= omega2+1e-13
        qs.append(q)
    print(f"{model}: 16 sweeps, c={c:.6g}, L={L:.6g}, max q={max(qs):.6g}, "
          f"theta={theta:.6g}, omega={math.sqrt(omega2):.6g}  "
          +("global" if nss else "a posteriori"))

if __name__=="__main__":
    for model in ("SS","NSS1","NSS2","PFC"):
        trial(model)

