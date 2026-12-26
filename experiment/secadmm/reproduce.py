"""Rebuild the SecADMM manuscript outputs from the supplied records."""
from pathlib import Path
import argparse, csv, hashlib, io, json, math, shutil, statistics as st, subprocess, sys, zipfile

here=Path(__file__).resolve().parent
diag=here/'frozen'
frozen_data=here.parent/'results'/'normalized'/'frozen'


def pack(source,out,suite):
    files=['e11_steps.csv','time_history.csv','profile.csv','results.txt']
    meta={}
    records=sorted((source/suite).glob("*/record.json"))
    if len(records)!=108:
        raise ValueError(f"expected 108 records, got {len(records)}")
    with zipfile.ZipFile(out/(suite+'.zip'),'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        for rec in records:
            name=rec.parent.name
            info=json.loads(rec.read_text())
            info.pop("host",None)
            for field in ("initial", "final"):
                path=rec.parent/'data'/(field+'.bin')
                if path.is_file():
                    info[field+'_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
            meta[name]=info
            for key in files:
                path=rec.parent/'data'/key
                if not path.exists():raise FileNotFoundError(path)
                z.writestr(name+'/'+key,path.read_bytes())
        z.writestr("runs.json",json.dumps(meta,indent=2))



def read(z,n,f):
    return list(csv.DictReader(io.StringIO(z.read(n+"/"+f+".csv").decode())))

methods=['ADMM','SECADMM','PSD']
labels=['ADMM','SecADMM','PSD']
cases=['SS1','SS2','NSS21','NSS22','PFC1','PFC2']
def tag(case):
    return ('NSS' if case.startswith('NSS') else case[:-1]), ('BDF2' if case[-1]=='2' else 'BE')
def measures(z):
    meta=json.loads(z.read('runs.json'))
    assert len(meta)==108
    assert len({m["binary"] for m in meta.values()})==1
    for case in cases:
        hashes={m['initial_sha256'] for key,m in meta.items() if key.startswith(case+'_') and not key.endswith('_0')}
        assert len(hashes)==1
    out=[]
    for name,m in sorted(meta.items()):
        case,method,r=name.split('_')
        assert m["args"]["threads"]==16 and not m["exit"]
        if r=='0':continue
        fields=dict(t.split("=",1) for t in z.read(name+'/results.txt').decode().splitlines()
                    if '=' in t and not t.startswith('='))
        assert fields['status']=='complete' and int(fields['failed_steps'])==0
        steps=read(z,name,"e11_steps")
        history=read(z,name,"time_history")
        profile=read(z,name,"profile")
        assert len(history)==len(steps)==len(profile)==100
        for j,(h,s) in enumerate(zip(history,steps),1):
            assert int(h["step"])==int(s["step"])==j
            assert h["accepted"]==s["accepted"]=="1" and float(h["R_h"])<=1.e-8
            assert math.isfinite(float(h["physical_residual"]))
            assert int(h["forward_fft"])+int(h["inverse_fft"])==int(s["solver_fft"])+int(s["acceptance_fft"])
            assert abs(float(h["solve_seconds"])-float(s["total_seconds"]))<1.e-9
            assert abs(float(s["total_seconds"])-sum(float(s[x]) for x in ("assembly_seconds","iteration_seconds","acceptance_seconds")))<1.e-9
        k=[int(h["iterations"]) for h in history]
        fft=sum(int(h["forward_fft"])+int(h["inverse_fft"]) for h in history)
        assert fft-4*sum(k)==dict(PFC1=1401,PFC2=1599).get(case,1001)
        seconds=sum(float(h['solve_seconds']) for h in history)
        assert math.isclose(seconds,float(fields['solve_seconds']),rel_tol=1.e-9)
        out.append(dict(case=case,method=method,repeat=r,sweeps=sum(k),fft=fft,seconds=seconds,
            failed_steps=int(fields['failed_steps']),
            per_sweep_ms=seconds*1000/sum(k),peak_MiB=max(int(p['peak_bytes']) for p in profile)/2**20,
            R_end=float(history[-1]['R_h']),abs_grid_end=float(steps[-1]['grid_residual']),
            mean_drift=max(abs(float(h['mass_error'])) for h in history),
            certificate=max(float(h['certificate']) for h in history),counts=k))
    return out

def sci(x):
    if x==0:return "0"
    m,e=('%.2e'%x).split('e')
    return '$'+m+r'\times 10^{'+str(int(e))+'}$'
def cost_tables(rows,out):
    with (out/'timings.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=[k for k in rows[0] if k!='counts'],extrasaction="ignore")
        w.writeheader();w.writerows(rows)
    trajectory=[r"\begin{tabular}{@{}llccc@{}}\hline",
                r"Model & Scheme & ADMM & SecADMM & PSD \\ \hline"]
    cost=[r"\begin{tabular}{@{}lllrrrrrr@{}}\hline",
          r"Model & Scheme & Solver & Iterations & FFTs & s & ms/iter. & MiB & Failures\\\hline"]
    last=[r"\begin{tabular}{@{}lllrrrr@{}}\hline",
          r"Model & Scheme & Solver & $R_{\rm end}$ & $\|r_{\rm end}\|_h$ & Mean drift & Certificate\\\hline"]
    plotrows=[]
    for c in cases:
        model,scheme=tag(c)
        tt=[model,scheme]; tr=['','']
        medians={}
        for l,method in enumerate(methods):
            group=[d for d in rows if d['case']==c and d['method']==method]
            assert len(group)==5
            left=([model,scheme] if not l else ['',''])+[labels[l]]
            assert all(d['counts']==group[0]['counts'] for d in group)
            ts=[d['seconds'] for d in group]
            med=st.median(ts);medians[method]=med
            d=group[0]
            peak=max(v["peak_MiB"] for v in group)
            tt.append(str(d['sweeps'])+r' / '+f'{med:.1f}')
            tr.append(f'[{min(ts):.1f}, {max(ts):.1f}]')
            last.append(' & '.join(left+[sci(max(g[k] for g in group)) for k in ['R_end','abs_grid_end','mean_drift','certificate']])+r' \\')
            failures=sum(g['failed_steps'] for g in group)
            cost.append(' & '.join(left+[str(d['sweeps']),str(d['fft']),f'{med:.2f}',f'{med*1000/d["sweeps"]:.2f}',f'{peak:.1f}',str(failures)])+r' \\')
        if len(medians)==3:print(c,medians,'relative to PSD:',medians['SECADMM']/medians['PSD'])
        trajectory.extend([' & '.join(tt)+r' \\',' & '.join(tr)+r' \\\hline'])
        last.append(r'\hline');cost.append(r'\hline')
        histories=[next(d['counts'] for d in rows if d['case']==c and d['method']==met) for met in methods]
        for step,values in enumerate(zip(*histories),1):
            plotrows.append([model,scheme,step,*values])
    with (out/'sweeps.csv').open('w',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(['model','scheme','step',*labels])
        writer.writerows(plotrows)
    for name,table in [('terminal',last),('trajectories',trajectory),('cost',cost)]:
        (out/(name+'.tex')).write_text('\n'.join(table+[r'\end{tabular}'])+'\n')


def invoke(script,*args):
    subprocess.run([sys.executable,str(script),*(str(a) for a in args)],check=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--data',type=Path,default=here/'data',help='directory containing timed.zip')
    p.add_argument('--raw',type=Path,help='Archive a fresh timed/ batch')
    a=p.parse_args()
    if not __debug__:p.error("Run with assertions enabled")
    out=a.out.resolve()
    if out.exists() and any(out.iterdir()):p.error("Please choose a fresh output location.")
    out.mkdir(exist_ok=True,parents=True)
    data=a.data
    if a.raw:
        data=out/'data'
        data.mkdir()
        pack(a.raw,data,'timed')
    joint=here.parent/'results'/'normalized'/'E13'/'analysis'/'statistics.csv'
    invoke(here/'mesh/mesh.py',out,'--joint',joint)
    with zipfile.ZipFile(data/'timed.zip') as z:
        if z.testzip() is not None:raise IOError("Corrupt timing archive")
        cost_tables(measures(z),out)
    dest=out/'frozen'
    for N in ['N64','N128','N256']:
        shutil.copytree(frozen_data/N,dest/N)
    invoke(diag/'summarize.py',dest)
    for f in (dest/'figures').iterdir():shutil.copy2(f,out/f.name)
    for f in ['mesh.tex','mesh_pair.tex','refinement.tex','sweeps.csv','trajectories.tex',
              'cost.tex','terminal.tex','ablation.tex','ablation_steps.tex','paired.tex']:
        if not (out/f).stat().st_size:raise ValueError(f)
    print('Rebuilt mesh, frozen and 2D timing tables and MATLAB inputs in',out)
if __name__=='__main__':main()
