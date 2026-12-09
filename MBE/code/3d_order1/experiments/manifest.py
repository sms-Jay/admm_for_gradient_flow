"""Selected three-dimensional experiments; importing this file runs no solves."""

from __future__ import annotations

from copy import deepcopy
import math


def identifier(value):
    return format(value, ".12g").replace("-", "m").replace(".", "p").replace("+", "")


def parameters(model="SS", method="ADMM", **overrides):
    values = dict(
        Nx=32, Ny=32, Nz=32, Lx=2 * math.pi, Ly=2 * math.pi, Lz=2 * math.pi,
        model=model, beta=2.0, rho=1.0 if model == "SS" else 2.0,
        epsilon=0.1, mobility=1.0, tau=0.01, T=1.0, alpha=1.0,
        method=method, admm_line_search=method == "ADMM_J",
        line_search_min=0.5, line_search_max=1.8,
        admm_atol=1e-10, admm_rtol=1e-8, pde_atol=1e-10, pde_rtol=1e-8,
        max_admm_iter=20000, energy_roundoff_factor=500.0, warm_start=True,
        spatial_backend="ccfd_lifted6", initial_condition="literature_two_mode",
        mean_height=0.0, seed=20261027, random_amplitude=0.001,
        preserve_initial_mean=True, num_threads=16, source="none",
        inner_history_step=2, checkpoint_every=100,
        snapshot_times="0,0.5,1",
    )
    values.update(overrides)
    return values


def build_manifest(smoke=False):
    runs = []
    for model in ("SS", "NSS"):
        if smoke:
            for method, label in (("ADMM", "ADMM"), ("ADMM_J", "Search"), ("PSD", "PSD")):
                run_id = f"{model}_smoke_{label}"
                p = parameters(model, method, Nx=8, Ny=8, Nz=8, tau=0.02, T=0.04,
                               initial_condition="smooth_modes", mean_height=0.2,
                               snapshot_times="0,0.02,0.04", checkpoint_every=1)
                runs.append(dict(run_id=run_id, model=model, category="efficiency",
                                 study_id=f"{model}_smoke", parameters=p))
            continue
        for steps in (20, 40, 80, 160):
            p = parameters(model, epsilon=math.sqrt(0.1), tau=1 / steps,
                           initial_condition="mms", source="mms_semidiscrete",
                           snapshot_times="0,1", inner_history_step=0,
                           admm_atol=1e-11, admm_rtol=1e-9,
                           pde_atol=1e-11, pde_rtol=1e-9)
            runs.append(dict(run_id=f"{model}_time_{steps}", model=model, category="accuracy",
                             study_id=f"{model}_time", parameters=p))
        for n in (8, 16, 24, 32):
            p = parameters(model, Nx=n, Ny=n, Nz=n, epsilon=math.sqrt(0.1),
                           initial_condition="mms", source="mms_space",
                           snapshot_times="0,1", inner_history_step=0,
                           admm_atol=1e-11, admm_rtol=1e-9,
                           pde_atol=1e-11, pde_rtol=1e-9)
            runs.append(dict(run_id=f"{model}_space_{n}", model=model, category="accuracy",
                             study_id=f"{model}_space", parameters=p))
        for epsilon in (0.1, 0.15, 0.2):
            p = parameters(model, "ADMM_J", Nx=64, Ny=64, Nz=64,
                           Lx=6.4, Ly=6.4, Lz=6.4, epsilon=epsilon, tau=0.1, T=50.0,
                           initial_condition="uniform_random", snapshot_times="0,1,10,50",
                           checkpoint_every=10)
            runs.append(dict(run_id=f"{model}_coarsening_eps{identifier(epsilon)}",
                             model=model, category="coarsening",
                             study_id=f"{model}_coarsening", parameters=p))
        for n in (16, 24, 32):
            for tau in (0.01, 0.1):
                for method, label in (("ADMM", "ADMM"), ("ADMM_J", "Search"), ("PSD", "PSD")):
                    p = parameters(model, method, Nx=n, Ny=n, Nz=n, tau=tau)
                    runs.append(dict(run_id=f"{model}_N{n}_dt{identifier(tau)}_{label}",
                                     model=model, category="efficiency",
                                     study_id=f"{model}_efficiency", parameters=p))
    return runs


def build_selection(smoke=False):
    runs = build_manifest(smoke)
    selection = dict(
        format_version=1,
        parameter_policy="rho values inherited from 2D candidates; no 3D optimum is asserted",
        coarsening=dict(epsilon_values=[0.1, 0.15, 0.2], time_steps=[0.1], final_time=50,
                        grid=64, domain=[6.4, 6.4, 6.4], seed=20261027,
                        random_base_n=128),
        models={},
    )
    for model in ("SS", "NSS"):
        chosen = [run for run in runs if run["model"] == model]
        selection["models"][model] = dict(
            rho=1 if model == "SS" else 2, beta=None if model == "SS" else 2,
            split_coefficient=1 if model == "SS" else 2,
            accuracy=dict(time=[r["run_id"] for r in chosen if r["study_id"] == f"{model}_time"],
                          space=[r["run_id"] for r in chosen if r["study_id"] == f"{model}_space"],
                          space_half_dt=[], spatial_interpretation="time_discrete_manufactured",
                          method="ADMM"),
            coarsening=[dict(epsilon=r["parameters"]["epsilon"], tau=r["parameters"]["tau"],
                             run_id=r["run_id"]) for r in chosen if r["category"] == "coarsening"],
            efficiency=[dict(Nx=r["parameters"]["Nx"], tau=r["parameters"]["tau"],
                             method=r["parameters"]["method"], run_id=r["run_id"])
                        for r in chosen if r["category"] == "efficiency"],
        )
    if smoke:
        # Smoke records exercise actual solver/residual plots. Accuracy and
        # coarsening remain explicitly pending, never relabelled as completed.
        formal = build_selection(False)
        selection["is_smoke"] = True
        for model in ("SS", "NSS"):
            selection["models"][model]["accuracy"] = deepcopy(formal["models"][model]["accuracy"])
            selection["models"][model]["coarsening"] = deepcopy(formal["models"][model]["coarsening"])
    return selection
