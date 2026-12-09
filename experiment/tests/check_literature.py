"""Bounded integration checks and a real-data fixture for the MATLAB reports.

The fixture changes grids and step counts explicitly. It is not a completed
literature experiment. Formal cases are checked from the generated manifest.
"""
from pathlib import Path
import csv
import json
import math
import os
import struct
import subprocess
import hashlib

import numpy as np


PROJECT = Path(__file__).resolve().parents[2]
EXPERIMENT = PROJECT / "experiment"
BUILD = EXPERIMENT / "build/literature"
FINGERPRINT = (BUILD / "source.sha256").read_text().strip()
fixture_version = hashlib.sha256((EXPERIMENT / "manifest.ps1").read_bytes() + Path(__file__).read_bytes()).hexdigest()[:8]
OUTPUT = EXPERIMENT / "build/literature_validation" / (FINGERPRINT[:12] + "_" + fixture_version)
OUTPUT.mkdir(parents=True, exist_ok=True)
ENV = os.environ.copy()
ENV["PATH"] = r"H:\MinGW\mingw64\bin;" + ENV["PATH"]
COMMAND = ". ./experiment/manifest.ps1; @(Get-ExperimentCases) | ConvertTo-Json -Depth 6"
catalog = json.loads(subprocess.check_output(
    ["powershell.exe", "-NoProfile", "-ExecutionPolicy", "RemoteSigned", "-Command", COMMAND],
    cwd=PROJECT, text=True, encoding="utf-8-sig",
))
BY_ID = {case["id"]: case for case in catalog}
assert len(BY_ID) == len(catalog)
for case in catalog:
    if case["model"] == "NSS":
        expected = math.sqrt((case["beta"] - 1) * (case["beta"] + .125))
        assert math.isclose(case["rho"], expected * case["rho_ratio"], rel_tol=1e-12)
    if case["study"] == "E1" and case["model"] != "PFC":
        assert case["final_time"] == 1 and case["source"] == "continuous"
        assert math.isclose(case["epsilon"] ** 2, .1) and case["nx"] == 512
    if case["model"] == "PFC" and case["role"] in ("temporal", "solver_check"):
        assert case["reference"].endswith("_reference_Nt8192")
    if case["study"].startswith("E1"):
        assert case["capture"] == "true"
        tau = case["final_time"] / case["steps"]
        levels = [round(float(t)/tau) for t in case["snapshots"].split(",")]
        assert levels == [round(case["steps"]*i/5) for i in range(6)]
        if case["method"] == "ADMM":
            assert case["history_step"] == round(case["steps"]/2)
    assert case["initial"] != "multi"
for model in ("SS", "NSS"):
    trajectory = BY_ID[f"E3_{model}_T1000"]
    assert trajectory["start_time"] == 0 and trajectory["final_time"] == 1000
    assert trajectory["steps"] == 100_000 and trajectory["order"] == 2
    assert trajectory["snapshots"] == "0,10,50,100,400,1000"
    assert not trajectory["replay"] and not trajectory["reference"]
    for method in ("ADMM", "ADMM_J", "PSD"):
        replay = BY_ID[f"E3_frozen_{model}_{method}"]
        assert replay["replay"] == trajectory["id"]
        assert replay["history_step"] * .01 == float(trajectory["replay_times"])
stage2 = BY_ID["E4_NSS_stage2_T6000"]
assert stage2["replay"] == "E3_NSS_T1000" and stage2["start_time"] == 1000
assert stage2["start_time"] + stage2["final_time"] == 6000
assert BY_ID["E4_NSS_stage3_T300000"]["start_time"] + BY_ID["E4_NSS_stage3_T300000"]["final_time"] == 300000
crystal = BY_ID["E5_PFC_single_Nt150"]
assert math.isclose(crystal["lx"], 20 * math.pi / (math.sqrt(3) / 2))
assert math.isclose(crystal["ly"], 12 * math.sqrt(3) * math.pi / (math.sqrt(3) / 2))
assert not math.isclose(crystal["lx"] / 256, crystal["ly"] / 266, rel_tol=1e-6)
rho_cases = [c for c in catalog if c["study"] == "E2rho"]
assert len(rho_cases) == 10 and all(c["model"] == "NSS" for c in rho_cases)
for method in ("ADMM", "ADMM_J"):
    scans = [c for c in rho_cases if c["role"] == "rho_scan" and c["method"] == method]
    assert sorted(c["rho_ratio"] for c in scans) == [2.0**j for j in range(-2, 3)]
    for scan in scans:
        assert scan["mode"] == "evolution" and scan["start_time"] == 0 and not scan["replay"]
        assert scan["order"] == 2 and scan["steps"] == 100 and scan["final_time"] == .4
        assert scan["history_step"] == 50 and scan["cold"] == "false"
        assert scan["repeat"] == 3


def report(path):
    return dict(line.split("=", 1) for line in path.read_text().splitlines() if "=" in line)


def configuration(template, identifier, **overrides):
    case = dict(BY_ID[template])
    case.update(id=identifier, nx=16, ny=16, threads=2, repeat=1,
                max_iterations=1000, history_step=0, capture="false",
                reference="", replay="", notes="DEVELOPMENT_GRID_AND_STEP_OVERRIDES")
    case.update(overrides)
    return case


def run_folder(identifier, repeat=1):
    suffix = "_fields" if identifier.startswith("E1_") else ""
    return OUTPUT / "runs" / identifier / f"repeat_{repeat}{suffix}"


def execute(case, pause=False, resume=False, repeat=1):
    folder = run_folder(case["id"], repeat)
    target = folder / "results.txt"
    if target.exists() and report(target).get("status") == "complete" and not pause:
        assert report(target)["source_sha256"] == FINGERPRINT
        return folder
    settings = dict(case)
    settings.pop("priority")
    settings["output"] = str(folder)
    for key in ("reference", "replay"):
        if settings[key]:
            path = run_folder(settings[key])
            settings[key] = str(path / "replay.bin" if key == "replay" else path)
    config = OUTPUT / (case["id"] + f"_repeat_{repeat}.cfg")
    config.write_text("".join(f"{key}={value}\n" for key, value in settings.items() if value != ""))
    args = [str(BUILD / "phase_experiment.exe"), "--config", str(config)]
    if pause:
        args += ["--stop_after", "1"]
    if resume:
        args += ["--resume", "true"]
    result = subprocess.run(args, env=ENV, cwd=PROJECT, text=True, capture_output=True)
    (OUTPUT / (case["id"] + f"_repeat_{repeat}" + ("_resume" if resume else "") + ".log")).write_text(result.stdout + result.stderr)
    assert result.returncode == 0, result.stdout + result.stderr
    if pause:
        assert (folder / "checkpoint.bin").read_bytes()[:7] == b"PFCHK02"
    else:
        info = report(target)
        assert info["status"] == "complete", info
        with (folder / "time_history.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        expected = case["steps"] if case["mode"] in ("evolution", "window") else 1
        assert len(rows) == expected
        assert all(row["accepted"] == "1" and float(row["R_h"]) <= case["tolerance"] for row in rows)
        assert (folder / "initial.bin").stat().st_size == case["nx"] * case["ny"] * 8
        assert math.isclose(float(info["hx"]), case["lx"] / case["nx"])
        assert math.isclose(float(info["hy"]), case["ly"] / case["ny"])
        print("passed", case["id"], flush=True)
    return folder


fixture = []


def add(case):
    if case["role"] in ("window", "replay"):
        case["repeat"] = 3
    for repeat in range(1, case["repeat"] + 1):
        execute(case, repeat=repeat)
    fixture.append(case)
    return case


for model, template in (("SS", "E1_MBE_SS_o2_N512_Nt40"), ("PFC", "E1_PFC_eps0p05_o2_Nt32")):
    case = configuration(template, f"E1_dev_{model}_fields", role="manual",
                         steps=10, capture="true", history_step=5)
    tau = case["final_time"] / case["steps"]
    case["snapshots"] = ",".join(str(step*tau) for step in range(0, 11, 2))
    folder = run_folder(case["id"])
    if not (folder / "final.bin").exists():
        execute(case, pause=True)
        execute(case, resume=True)
    add(case)
    with (folder / "fields.bin").open("rb") as fields:
        assert fields.read(7) == b"PFFLD01"
        assert struct.unpack("<ii", fields.read(8)) == (case["nx"], case["ny"])
        for step in range(0, 11, 2):
            saved_step, time = struct.unpack("<id", fields.read(12))
            assert saved_step == step and math.isclose(time, step*tau)
            fields.seek(8*case["nx"]*case["ny"], os.SEEK_CUR)
        assert not fields.read(1)
    with (folder / "iteration_history.csv").open() as history:
        iterations = list(csv.DictReader(history))
    assert len(iterations) > 1 and all(int(row["step"]) == 5 for row in iterations)
    assert float(iterations[-1]["R_h"]) <= case["tolerance"]


# Actual continuous literature source and startup, on explicitly reduced grids.
for model in ("SS", "NSS"):
    for order in (1, 2):
        template = f"E1_MBE_{model}_o{order}_N512_Nt40"
        for steps in (8, 16, 32):
            case = add(configuration(template, f"dev_E1_{model}_o{order}_{steps}", steps=steps))
            if steps == 8:
                folder = OUTPUT / "runs" / case["id"] / "repeat_1"
                x = (np.arange(16) + .5) * 2 * np.pi / 16
                y = x[:, None]
                time = 1 / steps
                a = math.cos(time)
                field = a * np.sin(x)[None, :] * np.sin(y)
                px = a * np.cos(x)[None, :] * np.sin(y)
                py = a * np.sin(x)[None, :] * np.cos(y)
                squared = px * px + py * py
                hgg = -field * squared + 2 * a * np.cos(x)[None, :] * np.cos(y) * px * py
                derivative = -math.sin(time) * np.sin(x)[None, :] * np.sin(y)
                expected = derivative + .4 * field
                if model == "SS":
                    expected += 2 * field * (squared - 1) - 2 * hgg
                else:
                    expected -= 2 * field / (1 + squared) + 2 * hgg / (1 + squared) ** 2
                saved = np.fromfile(folder / "source_first.bin").reshape(16, 16).T
                assert np.max(np.abs(saved - expected)) < 1e-11
        add(configuration(template, f"dev_E1_{model}_o{order}_tight", study="E1check",
                          role="inner_check", steps=32, tolerance=1e-10))
        add(configuration(template, f"dev_E1_{model}_o{order}_space", study="E1check",
                          role="spatial_check", nx=32, ny=32, steps=32))
        for method in ("ADMM_J", "PSD"):
            add(configuration(template, f"dev_E1_{model}_o{order}_{method}", study="E1check",
                              role="solver_check", steps=16, method=method))

for epsilon in (.05, .5):
    tag = "0p05" if epsilon == .05 else "0p5"
    template = f"E1_PFC_eps{tag}_reference_Nt8192"
    coarse = add(configuration(template, f"dev_PFC_{tag}_ref64", steps=64))
    fine = add(configuration(template, f"dev_PFC_{tag}_ref128", role="reference_check", steps=128,
                             reference=coarse["id"]))
    initial = np.fromfile(OUTPUT / "runs" / fine["id"] / "repeat_1/initial.bin").reshape(16, 16)
    x = ((np.arange(16) + .5) * 32 / 16)[:, None]
    y = x.T
    expected = (.07 - .02 * np.cos(2*np.pi*(x-12)/32) * np.sin(2*np.pi*(y-1)/32)
                + .02 * np.cos(np.pi*(x+10)/32)**2 * np.cos(np.pi*(y+3)/32)**2
                - .01 * np.sin(4*np.pi*x/32)**2 * np.sin(4*np.pi*(y-6)/32)**2)
    assert np.max(np.abs(initial-expected)) < 1e-15
    for order in (1, 2):
        for steps in (4, 8, 16):
            add(configuration(f"E1_PFC_eps{tag}_o{order}_Nt32", f"dev_E1_PFC_{tag}_o{order}_{steps}",
                              order=order, steps=steps, reference=coarse["id"]))
for model in ("SS", "NSS"):
    coarse = add(configuration(f"E1_MBE_{model}_time_reference_Nt5120", f"dev_{model}_time_ref64", steps=64))
    add(configuration(f"E1_MBE_{model}_time_reference_Nt10240", f"dev_{model}_time_ref128", steps=128,
                      reference=coarse["id"]))
for n in (12, 16):
    for method in ("ADMM", "ADMM_J", "PSD"):
        add(configuration(f"E2_PSD_SS_N128_{method}", f"dev_E2_N{n}_{method}", nx=n, ny=n))

# Continuation with the same step, and a BE restart at a changed step.
ss = configuration("E4_SS_early_T10", "dev_SS_early", nx=12, ny=12, steps=4,
                   final_time=.04, snapshots="0,.04", replay_times=".02,.04")
execute(ss)
continued = configuration("E3_SS_T1000", "dev_SS_continue", nx=12, ny=12, steps=4,
                          final_time=.04, start_time=.04, history_step=5, mode="window", restart="false",
                          snapshots=".04,.06,.08", replay_times=".06", replay=ss["id"])
execute(continued)
full = configuration("E4_SS_early_T10", "dev_SS_full", nx=12, ny=12, steps=8,
                     final_time=.08, snapshots="0,.08", replay_times="")
full_folder = execute(full)
continued_folder = OUTPUT / "runs" / continued["id"] / "repeat_1"
assert np.max(np.abs(np.fromfile(full_folder / "final.bin") - np.fromfile(continued_folder / "final.bin"))) < 1e-10
nss = configuration("E3_NSS_T1000", "dev_NSS_early", nx=12, ny=12, steps=4,
                    final_time=.04, snapshots="0,.02,.04", replay_times=".02,.04")
execute(nss)
segment = configuration("E4_NSS_stage2_T6000", "dev_NSS_restart", nx=12, ny=12, steps=2,
                        final_time=.08, start_time=.04, history_step=5, replay=nss["id"],
                        snapshots=".04,.08,.12", replay_times="")
execute(segment)
assert report(OUTPUT / "runs" / segment["id"] / "repeat_1/results.txt")["startup"] == "backward_euler"
rejected = subprocess.run(
    [str(BUILD / "phase_experiment.exe"), "--config", str(OUTPUT / "dev_NSS_restart_repeat_1.cfg"),
     "--restart", "false", "--output", str(OUTPUT / "rejected_changed_step")],
    env=ENV, cwd=PROJECT, capture_output=True, text=True,
)
assert rejected.returncode != 0 and "BE restart" in rejected.stderr
assert np.array_equal(np.fromfile(OUTPUT / "runs" / ss["id"] / "repeat_1/initial.bin"),
                      np.fromfile(OUTPUT / "runs" / nss["id"] / "repeat_1/initial.bin"))
assert abs(float(report(OUTPUT / "runs" / ss["id"] / "repeat_1/results.txt")["actual_initial_mean"])) > 1e-12

for model in ("SS", "NSS"):
    add(configuration(f"E3_{model}_T1000", f"dev_{model}_coarsening", nx=512, ny=512, threads=16,
                      steps=5, final_time=.05, snapshots="0,.01,.02,.03,.04,.05", replay_times=""))

# Exact published rectangular geometry and lattice initializer, a bounded prefix.
crystal = add(configuration("E5_PFC_single_Nt150", "dev_E5_tau1", nx=256, ny=266, steps=2,
                            final_time=2, snapshots="0,1,2", replay_times="1,2"))
initial = np.fromfile(OUTPUT / "runs" / crystal["id"] / "repeat_1/initial.bin").reshape(256, 266)
x = ((np.arange(256) + .5) * crystal["lx"] / 256)[:, None]
y = ((np.arange(266) + .5) * crystal["ly"] / 266)[None, :]
q = math.sqrt(3)/2
b = math.sqrt(.325)/2
amplitude = .8*(b+math.sqrt(15*.325-36*b*b)/3)
window = np.maximum(0,1-((x-crystal['lx']/2)**2+(y-crystal['ly']/2)**2)/(crystal['lx']/6)**2)**2
expected = b + amplitude*window*(np.cos(q*y/math.sqrt(3))*np.cos(q*x)-.5*np.cos(2*q*y/math.sqrt(3)))
# Coordinate evaluation order and independent libm implementations differ by
# a few ulps after multiplication by the global lattice phase.
assert np.max(np.abs(initial-expected)) < 64*np.finfo(float).eps
add(configuration("E5_PFC_single_Nt300", "dev_E5_tau05", nx=256, ny=266, steps=4,
                  final_time=2, snapshots="0,1,2", replay_times=""))

for model in ("SS", "NSS", "PFC"):
    for method in ("ADMM", "ADMM_J", "PSD"):
        template = f"E3_{model}_o2_{method}"
        overrides = dict(nx=12 if model != "PFC" else 24, ny=12 if model != "PFC" else 26,
                         steps=4, final_time=4 * (.01 if model == "SS" else .004 if model == "NSS" else 1),
                         history_step=4, snapshots="")
        add(configuration(template, f"dev_E3_{model}_{method}", **overrides))
        source = ss if model == "SS" else nss if model == "NSS" else crystal
        replay_case = configuration(f"E3_frozen_{model}_{method}", f"dev_frozen_{model}_{method}",
                                    nx=source["nx"], ny=source["ny"], steps=source["steps"],
                                    final_time=source["final_time"], start_time=0,
                                    replay=source["id"], history_step=2)
        add(replay_case)
    for method in ("ADMM", "PSD"):
        overrides.update(tolerance=1e-9)
        add(configuration(f"E3_{model}_o2_tight_{method}", f"dev_E3_{model}_tight_{method}", **overrides))
for template in rho_cases:
    case = add(configuration(template["id"], "dev_" + template["id"], nx=12, ny=12, steps=4,
                             final_time=.016, history_step=2, repeat=template["repeat"]))
    for repeat in range(1, case["repeat"] + 1):
        with (run_folder(case["id"], repeat) / "iteration_history.csv").open() as stream:
            iterations = list(csv.DictReader(stream))
        assert iterations and all(row["step"] == "2" for row in iterations)

# Checkpoint/restart preserves the solver's canonical state.
paused = configuration("E1_MBE_SS_o2_N512_Nt40", "dev_checkpoint", steps=4, final_time=.1)
if not (OUTPUT / "runs" / paused["id"] / "repeat_1/final.bin").exists():
    execute(paused, pause=True)
    execute(paused, resume=True)
direct = dict(paused, id="dev_checkpoint_direct")
execute(direct)
u = np.fromfile(OUTPUT / "runs" / paused["id"] / "repeat_1/final.bin")
v = np.fromfile(OUTPUT / "runs" / direct["id"] / "repeat_1/final.bin")
assert np.max(np.abs(u-v)) < 1e-12

# A single accepted step at the actual E1 grid exercises stiff-residual handling.
for model in ("SS", "NSS"):
    stiff = configuration(f"E1_MBE_{model}_o2_N512_Nt40", f"dev_stiff_{model}",
                          nx=512, ny=512, steps=2, final_time=.05, max_iterations=400)
    execute(stiff)

# Exact histories isolate startup/BDF2 consistency from spatial truncation.
probe = OUTPUT / "local_consistency.cpp"
probe.write_text('#include "' + (EXPERIMENT / 'src/Experiment.cpp').as_posix() + '"\n' + r'''
int main() {
    using namespace experiment;
    configure_parallelism(2);
    for (const std::string model : {"SS", "NSS"}) {
        for (int order : {1, 2}) {
            double previous = 0, rate = 0;
            for (double tau : {.025, .0125, .00625, .003125}) {
                Parameters p;
                p.model=model; p.initial="literature_mms"; p.source="semidiscrete";
                p.nx=p.ny=16; p.epsilon=std::sqrt(.1); p.steps=1;
                p.final_time=tau; p.order=order; p.threads=2; p.validate();
                Grid grid(p.nx,p.ny,p.lx,p.ly,true);
                Target target(grid,p);
                auto old=manufactured_field(grid,p,.5-tau);
                auto older=manufactured_field(grid,p,.5-2*tau);
                CellField source,exact,residual,expected(old.size()),delta(old.size()),lap,lap2;
                manufacture(target,.5,source,exact);
                target.assemble(old,older,source,order==2);
                FourierField hat;
                target.forward(exact,hat); target.residual_spectral(exact,hat,residual);
                for(int i=0;i<p.nx;++i) for(int j=0;j<p.ny;++j) {
                    auto index=grid.idx_center(i,j);
                    double history=order==2?2*old[index]-.5*older[index]:old[index];
                    double extrapolation=order==2?2*old[index]-older[index]:old[index];
                    double derivative=-std::sin(.5)*std::sin(grid.x_center(i))*std::sin(grid.y_center(j));
                    expected[index]=(target.a*exact[index]-history)/tau-derivative;
                    delta[index]=exact[index]-extrapolation;
                }
                grid.K_h(delta,lap);
                for(std::size_t i=0;i<delta.size();++i) {
                    expected[i]+=target.c*lap[i]; delta[i]=exact[i]-old[i];
                }
                grid.K_h(delta,lap); grid.K_h(lap,lap2);
                for(std::size_t i=0;i<delta.size();++i) {
                    expected[i]+=target.eta*lap2[i]; delta[i]=residual[i]-expected[i];
                }
                if(target.norm(delta)>1e-9) return 1;
                double error=target.norm(residual);
                if(previous>0) rate=std::log2(previous/error);
                previous=error;
            }
            std::cout<<model<<" local order "<<order<<" observed "<<rate<<std::endl;
            if(std::abs(rate-order)>.1) return 2;
        }
    }
}
''')
objects = [path for path in (BUILD / "CMakeFiles/phase_experiment.dir").rglob("*.obj")
           if path.name in ("Grid.cpp.obj", "NonlinearSolver.cpp.obj", "lineSearch.cpp.obj")]
assert len(objects) == 5
compiler = [r"H:\MinGW\mingw64\bin\g++.exe", "-O2", "-std=c++17", "-fopenmp", str(probe)]
for include in (EXPERIMENT / "include", BUILD / "generated", PROJECT / "MBE/code/2d_order1/include",
                PROJECT / "PFC/code/2d_order2/include"):
    compiler.append("-I" + str(include))
compiler += list(map(str, objects)) + ["-o", str(OUTPUT / "local_consistency.exe")]
subprocess.run(compiler, cwd=PROJECT, env=ENV, check=True)
result = subprocess.run([str(OUTPUT / "local_consistency.exe")], cwd=PROJECT, env=ENV,
                        capture_output=True, text=True)
(OUTPUT / "local_consistency.log").write_text(result.stdout + result.stderr)
assert result.returncode == 0, result.stdout + result.stderr
print(result.stdout, flush=True)

with (OUTPUT / "plan.csv").open("w", newline="", encoding="utf-8") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(fixture[0]))
    writer.writeheader()
    writer.writerows(fixture)
print("VALIDATION_FIXTURE=" + str(OUTPUT), flush=True)
