"""Declared experiment configurations; importing this module performs no runs."""

from __future__ import annotations

from dataclasses import dataclass, field
import math


@dataclass
class Experiment:
    run_id: str
    case_id: str
    study_id: str
    priority: str
    parameters: dict
    variant: str = "baseline"
    metadata: dict = field(default_factory=dict)


def configuration(**overrides):
    values = dict(
        Nx=128,
        Ny=128,
        Lx=2 * math.pi,
        Ly=2 * math.pi,
        epsilon=math.sqrt(0.1),
        mobility=1.0,
        tau=0.01,
        T=1.0,
        rho=1.0,
        alpha=1.0,
        admm_atol=1e-10,
        admm_rtol=1e-8,
        pde_atol=1e-10,
        pde_rtol=1e-8,
        max_admm_iter=20000,
        energy_roundoff_factor=500.0,
        warm_start=True,
        spatial_backend="ccfd_lifted4",
        initial_condition="literature_two_mode",
        mean_height=0.0,
        seed=20261027,
        save_every=2147483647,
        save_inner_history=False,
        inner_history_step=0,
        num_threads=0,
        experiment_mode="physical",
        source="none",
        snapshot_times="0,1",
        checkpoint_every=1000,
        checkpoint_keep=1,
        preserve_initial_mean=True,
        random_amplitude=0.001,
        compact_output=True,
    )
    values.update(overrides)
    return values


def identifier(value):
    return format(value, ".12g").replace("-", "m").replace(".", "p").replace("+", "")


def build_manifest():
    """The 62 active studies; old identifiers remain stable for result reuse."""
    experiments = []
    precision = dict(admm_atol=1e-11, admm_rtol=1e-9, pde_atol=1e-11, pde_rtol=1e-9)
    random_metadata = dict(
        random_base_n=512, random_generator="numpy.random.PCG64",
        random_transfer="periodic_bilinear_cell_centers", initial_mean_policy="preserve_generated_mean",
    )
    scope = "same_CCFD_convex_splitting_equation"

    def parameters(model, **values):
        result = configuration(**values)
        if model == "NSS":
            result.update(model="NSS", beta=2.0)
        return result

    def add(run_id, case, study, values, *, metadata=None, variant="baseline", priority="P2"):
        experiments.append(Experiment(run_id, case, study, priority, values, variant, metadata or {}))

    for model in ("SS", "NSS"):
        rho = 1.0 if model == "SS" else 2.0
        for steps in (20, 40, 80, 160, 320, 640):
            values = parameters(model, tau=1 / steps, source="mms_semidiscrete", initial_condition="mms")
            if model == "SS":
                values["snapshot_times"] = "0,0.2,0.4,0.6,0.8,1" if steps == 640 else "0,1"
                add(f"E1_time_semidiscrete_{steps}", "E1", "E1_time_semidiscrete", values,
                    priority="P0")
            else:
                values.update(precision, rho=rho, num_threads=16)
                add(f"NSS_time_{steps}", model, "NSS_selected_time", values,
                    metadata=dict(selected_suite=True, accuracy_axis="dt"))
        for n in (16, 32, 64, 128):
            values = parameters(model, Nx=n, Ny=n, rho=rho, source="mms_space",
                                initial_condition="mms", num_threads=16, **precision)
            add(f"{model}_space_{n}", model, f"{model}_selected_space", values,
                metadata=dict(selected_suite=True, accuracy_axis="h",
                              manufactured_source="time_discrete_continuous_space"))

        for epsilon in (0.03, 0.05, 0.1):
            values = parameters(model, Nx=256, Ny=256, Lx=12.8, Ly=12.8,
                                epsilon=epsilon, mobility=1.0, tau=0.1, T=50.0, rho=rho,
                                snapshot_times="0,1,10,50", inner_history_step=2,
                                initial_condition="uniform_random",
                                checkpoint_every=10, num_threads=16, method="ADMM_J",
                                admm_line_search=True, line_search_min=0.5, line_search_max=1.8)
            metadata = dict(random_metadata, comparison_pair="random_N256_dt0p1",
                            comparison_scope=scope)
            if model == "SS" and epsilon == 0.03:
                metadata.update(benchmark_campaign="three_methods_20261103",
                                measurement_origin="current_campaign",
                                comparison_baseline="E7_eff_random_dt0p1_ADMM")
                add("E7_eff_random_dt0p1_Search", "E7", "E7_efficiency_random", values,
                    metadata=metadata, variant="search")
            elif model == "NSS" and epsilon == 0.03:
                metadata.update(model="NSS", random_base_case="E7",
                                benchmark_campaign="nss_rho_larger_20261103",
                                measurement_origin="larger_rho_current_run",
                                rho_comparison_run="NSS_random_dt0p1_Search",
                                reused_psd_run="NSS_random_dt0p1_PSD",
                                comparison_baseline="NSS_random_dt0p1_ADMM_rho2")
                add("NSS_random_dt0p1_Search_rho2", model, "NSS_rho_random", values,
                    metadata=metadata, variant="search")
            else:
                metadata.update(selected_suite=True, random_base_case="E7",
                                benchmark_campaign="model_suite_20261104",
                                measurement_origin="current_suite")
                if model == "NSS":
                    metadata["model"] = "NSS"
                add(f"{model}_coarsening_eps{identifier(epsilon)}_dt0p1", model,
                    f"{model}_selected_coarsening", values, metadata=metadata, variant="search")

        for n in (64, 128, 256):
            for dt in (0.01, 0.1):
                suffix = f"N{n}_dt{identifier(dt)}"
                for method, label in (("ADMM", "ADMM"), ("ADMM_J", "Search"), ("PSD", "PSD")):
                    values = parameters(model, Nx=n, Ny=n, epsilon=0.03, tau=dt,
                                        rho=rho, snapshot_times="0,0.5,1", inner_history_step=2,
                                        num_threads=16, method=method)
                    if method == "ADMM_J":
                        values.update(admm_line_search=True, line_search_min=0.5, line_search_max=1.8)
                    metadata = dict(comparison_scope=scope, comparison_pair=f"smooth_{suffix}")
                    variant = "search" if method == "ADMM_J" else method.lower()
                    if model == "SS":
                        metadata.update(benchmark_campaign="three_methods_20261103",
                                        measurement_origin="current_campaign")
                        if method != "ADMM":
                            metadata["comparison_baseline"] = f"E7_eff_{suffix}_ADMM"
                        add(f"E7_eff_{suffix}_{label}", "E7", "E7_efficiency_smooth", values,
                            metadata=metadata, variant=variant)
                    elif method == "PSD":
                        values["rho"] = math.sqrt(17.0 / 8.0)  # Stored but unused by PSD.
                        metadata.update(model="NSS", benchmark_campaign="nss_three_methods_20261103",
                                        measurement_origin="current_campaign",
                                        comparison_baseline=f"NSS_{suffix}_ADMM")
                        add(f"NSS_{suffix}_PSD", model, "NSS_efficiency_smooth", values,
                            metadata=metadata, variant=variant)
                    else:
                        metadata.update(model="NSS", rho_comparison_run=f"NSS_{suffix}_{label}",
                                        reused_psd_run=f"NSS_{suffix}_PSD")
                        if n == 256:
                            metadata.update(benchmark_campaign="nss_rho_larger_20261103",
                                            measurement_origin="larger_rho_current_run")
                            study = "NSS_rho_smooth"
                        else:
                            metadata.update(selected_suite=True, benchmark_campaign="model_suite_20261104",
                                            measurement_origin="current_suite")
                            study = "NSS_selected_efficiency"
                        if method == "ADMM_J":
                            metadata["comparison_baseline"] = f"NSS_{suffix}_ADMM_rho2"
                        add(f"NSS_{suffix}_{label}_rho2", model, study, values,
                            metadata=metadata, variant=variant)
    return experiments
