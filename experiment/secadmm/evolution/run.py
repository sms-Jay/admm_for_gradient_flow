"""E13, E15 and E20. Use the production solver and a fresh directory per case."""
import argparse, os, subprocess, time, json, hashlib, datetime
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parents[2]
CASES = json.loads((ROOT/"secadmm/cases.json").read_text())

def check_film_case(cfg):
    """Keep the long trajectory independent of changes to the timing cases."""
    expected = dict(model="SS", method="SECADMM", initial="literature_random",
                    source="none", mode="evolution", order=2, nx=512, ny=512,
                    rng_grid=512, lx=12.8, ly=12.8, amplitude=.05, seed=2026,
                    mean=0, mobility=1, sigma=.125, epsilon=.03, rho=1,
                    regularity_safe=True, start_time=0, final_time=1000.,
                    steps=100000, max_iterations=20000, tolerance=1e-8,
                    state_tolerance=1e-8, absolute_tolerance=0., grid_normalized=False)
    wrong = [f"{k}: expected {v}, got {cfg.get(k)}"
             for k,v in expected.items() if cfg.get(k)!=v]
    frames = {float(t) for t in cfg["snapshots"].split(",")}
    if not {0,10,50,100,400,1000}.issubset(frames):
        wrong.append("missing a required field time")
    if wrong:
        raise ValueError("SS long-run configuration mismatch. " + ". ".join(wrong))

def plan(suite, threads, length, tol, smooth=False, *, normalized=True, grid=512):
    # The tolerance study imports this planner to match the E13 histories.
    if suite == "E20":
        if grid == 512:
            if not normalized:
                raise ValueError("The 512 x 512 SS study uses normalized stopping.")
            args = dict(CASES["timed"]["SS2"], nx=512, ny=512, threads=threads,
                        steps=100000, final_time=1000., max_iterations=20000,
                        checkpoint_every=100, history_step=50000, role="E15",
                        tolerance=1e-8, absolute_tolerance=0., grid_normalized=False,
                        snapshots="0,0.01,0.1,1,2.5,5,10,25,50,100,150,200,250,300,350,"
                                  "400,450,499.97,499.98,499.99,500,550,600,650,700,"
                                  "750,800,850,900,950,999.97,999.98,999.99,1000")
            check_film_case(args)
            yield "SS_N512_S100000_normalized", args
            return
        # Keep the physical SS initialization and the E15 energy-balance output.
        # Restart at t=0. No fields or split states are read from the short run.
        key, args = next((key, cfg) for key, cfg in plan("E15", threads, 50000, tol,
                                                      normalized=normalized)
                         if cfg["model"] == "SS")
        times = (0, .01, .1, 1, 2.5, 5, 10, 25, 50, 100, 150, 200,
                 249.97, 249.98, 249.99, 250, 300, 350, 400, 450,
                 499.97, 499.98, 499.99, 500)
        args.update(history_step=25000, snapshots=",".join(map(str, times)))
        yield key + ("_normalized" if normalized else ""), args
        return
    for name in ("PFC", "NSS2", "SS", "NSS1"):
        if suite=="E15" and name=="NSS1":
            continue
        cfg = CASES["smooth"][name] if suite=="E13" or smooth else CASES["timed"][name+"2"]
        tau = cfg["final_time"] if suite=="E13" or smooth else (1 if name=="PFC" else .01)
        grids = ((32,64,128,256) if name=="PFC" else (64,128,256)) if suite=="E13" else ((128,) if smooth else (256,))
        for n in grids:
            for steps in ((100,200,400,800) if name=="PFC" else (100,200,400)) if suite=="E13" else (length,):
                T = tau*(100 if suite=="E13" else steps)
                frames = [0,1,steps//10,steps//4,steps//2,steps] if suite=="E15" else [0,steps]
                suffix = "" if tol==(1.e-8 if normalized else 1.e-6) else "_tight"
                args = dict(cfg,nx=n,ny=266 if suite=="E15" and name=="PFC" and not smooth else n, role=suite,
                            mode="evolution",start_time=0,steps=steps,final_time=T,
                            snapshots=",".join(str(T*j/steps) for j in frames),cold=False,
                            restart=True,threads=threads,absolute_tolerance=0.0 if normalized else tol,
                            tolerance=tol,
                            max_iterations=160,grid_normalized=False,checkpoint_every=100)
                yield f"{name}_N{n}_S{steps}{suffix}",args

def launch(item):
    key,cfg=item
    path=opt.out/key
    dest=path/"data"
    rec=path/"record.json"
    continuing = False
    if rec.exists():
        old=json.loads(rec.read_text())
        if opt.resume and cfg==old["args"] and binary==old["binary"] and old.get("exit")==0:
            verify(dest,cfg)
            return
        continuing = (opt.resume and opt.suite == "E20" and cfg == old["args"]
                      and binary == old["binary"] and (dest/"checkpoint.bin").is_file())
        if not continuing:
            raise FileExistsError(path)
    path.mkdir(parents=True,exist_ok=continuing)
    command=[str(opt.exe),"--id",key,"--output",str(dest)]
    for k,v in cfg.items():
        command+=["--"+k,str(v).lower() if isinstance(v,bool) else str(v)]
    env=dict(os.environ,OMP_DYNAMIC="FALSE",OMP_NUM_THREADS=str(cfg["threads"]))
    if opt.suite == "E20":
        env.pop("OMP_WAIT_POLICY", None)
    else:
        env["OMP_WAIT_POLICY"]="PASSIVE"
    if continuing:
        command += ["--resume", "true"]
        meta = old
        meta.setdefault("resumed", []).append(datetime.datetime.now().isoformat())
    else:
        meta=dict(args=cfg,binary=binary,timestamp=datetime.datetime.now().isoformat(),command=command)
    rec.write_text(json.dumps(meta,indent=2))
    t=time.perf_counter()
    with (path/"console.txt").open("a" if continuing else "w") as log:
        code=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,env=env).returncode
    meta.update(exit=code,wall=time.perf_counter()-t)
    rec.write_text(json.dumps(meta,indent=2))
    print(key,code,round(meta["wall"],2),flush=True)
    if code==0:
        verify(dest,cfg)
    else:
        print((path/"console.txt").read_text()[-300:],flush=True)
    return code

def verify(dest,cfg):
    from summarize import check, iteration_data, read
    steps=read(dest/"time_history.csv")
    balance=read(dest/"balance.csv")
    check(len(steps)==len(balance)==cfg["steps"], "Incomplete time history")
    grid=cfg["absolute_tolerance"]>0
    residuals=read(dest/("absolute_summary.csv" if grid else "e11_steps.csv"))
    check(len(residuals)==len(steps), "Incomplete stopping history")
    delta=cfg["absolute_tolerance"] if grid else cfg["tolerance"]
    history=iteration_data(dest,[int(t["iterations"]) for t in steps],delta,normalized=not grid)
    for i,(t,r,b) in enumerate(zip(steps,residuals,balance),1):
        check(i==int(t["step"])==int(r["step"])==int(b["step"]) and
              int(t["accepted"])==int(r["accepted"])==1, f"Acceptance at step {i}")
        check(int(t["iterations"])==int(r["first_below_tolerance" if grid else "first_below"]),
              f"Wrong first crossing at step {i}")
        endpoint=float(r["grid_residual"] if grid else t["R_h"])
        check(0<=endpoint<=delta and endpoint==next(history)[-1],f"Wrong residual at step {i}")
        change=float(t["energy" if i==1 else "modified_energy"])-float(b["previous"])
        gap=change+float(b["dissipation"])-float(b["work"])
        check(float(t["certificate"])<=float(b["bound"]) and
              abs(gap-float(t["certificate"]))<=float(b["bound"]), f"Energy balance at step {i}")
    check(next(history,None) is None, "Unexpected extra time level")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("suite",choices=["E13","E15","E20"])
    p.add_argument("--exe",type=Path,default=ROOT/"build/extension/phase_experiment.exe")
    p.add_argument("--out",type=Path)
    p.add_argument("--threads",type=int,default=3)
    p.add_argument("--jobs",type=int,default=3)
    p.add_argument("--length",type=int,default=1000)
    p.add_argument("--grid", type=int, choices=(256,512), help="E20 only. Default 512 for the normalized study.")
    p.add_argument("--tol",type=float,help="Override the tolerance for a tighter control.")
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--normalized",action="store_true",default=True,
                      help="Use the maintained normalized projected gradient (default, 1e-8).")
    mode.add_argument("--absolute",dest="normalized",action="store_false",
                      help="Reproduce the archived absolute grid test (default tolerance 1e-6).")
    p.add_argument("--only",nargs="+")
    p.add_argument("--resume",action="store_true")
    p.add_argument("--plan",action="store_true",help="List cases and stop without running the solver.")
    p.add_argument("--smooth",action="store_true",help="Additional E15 smooth trajectories on the 128 grid")
    opt=p.parse_args()
    if opt.suite == "E20" and (opt.smooth or opt.length != 1000 or opt.only):
        p.error("E20 uses one random SS trajectory. Omit --smooth, --length and --only.")
    if opt.grid is not None and opt.suite!="E20": p.error("--grid is for E20")
    if opt.grid is None: opt.grid=512 if opt.normalized else 256
    if opt.suite=="E20" and opt.grid==512 and not opt.normalized: p.error("Use normalized stopping for N=512")
    if opt.smooth and opt.suite!="E15": p.error("--smooth is for E15")
    default_tol=1e-8 if opt.normalized else 1e-6
    if opt.tol is None:
        opt.tol=default_tol
    if not 0 < opt.tol <= default_tol or (opt.suite=="E20" and opt.tol!=default_tol):
        p.error("Only E13 and E15 support tighter positive control tolerances.")
    base=ROOT/"results"
    if opt.normalized and opt.suite!="E20":
        base=base/"normalized"
    opt.out=opt.out or base/opt.suite/("smooth" if opt.smooth else ".")
    tasks=[t for t in plan(opt.suite,opt.threads,opt.length,opt.tol,opt.smooth,
                           normalized=opt.normalized, grid=opt.grid)
           if not opt.only or t[0] in opt.only or t[0].split("_")[0] in opt.only]
    if not tasks: p.error("no matching cases")
    tasks.sort(key=lambda x: x[1]["steps"]*x[1]["nx"]**2, reverse=True)
    if opt.plan:
        for key,cfg in tasks:
            print(opt.out/key,"R_h" if opt.normalized else "grid_residual",
                  cfg["tolerance"],cfg["steps"],cfg["final_time"]/cfg["steps"])
            if opt.suite=="E20":
                print(f"SS {cfg['nx']} x {cfg['ny']}, L={cfg['lx']}, T={cfg['final_time']}, "
                      f"epsilon={cfg['epsilon']}, seed={cfg['seed']}, threads={cfg['threads']}")
        raise SystemExit(0)
    binary=hashlib.sha256(opt.exe.read_bytes()).hexdigest()
    with ThreadPoolExecutor(max_workers=opt.jobs) as ex:
        status=list(ex.map(launch,tasks))
    raise SystemExit(int(any(status)))
