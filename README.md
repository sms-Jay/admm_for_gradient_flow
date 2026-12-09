# ADMM solvers for MBE and phase-field crystal models

This repository contains C++ solvers and numerical experiments for molecular beam epitaxy (MBE) with slope selection (SS) and without slope selection (NSS), and for the standard phase-field crystal (PFC) equation. The solvers combine periodic cell-centered finite differences with convex-splitting time discretizations. The time integrators include backward Euler (BE) and stabilized second-order backward differentiation (BDF2) with BE startup.

The experiments compare the alternating direction method of multipliers (ADMM), its line-search variant ADMM-Search, and preconditioned steepest descent (PSD) where configured. They also cover discretization accuracy, coarsening, and crystal growth.

## Repository layout

| Path | Contents |
| --- | --- |
| [`MBE/code/`](MBE/code/) | Two- and three-dimensional MBE solvers |
| [`PFC/code/`](PFC/code/) | Two- and three-dimensional PFC solvers |
| [`experiment/`](experiment/) | Shared experiment driver, case definitions, and batch runner |
| [`experiment/matlab/`](experiment/matlab/) | Post-processing and figure generation |
| [`experiment/slurm/`](experiment/slurm/) | Linux build helper and Slurm scripts for long simulations |
| [`experiment/tests/`](experiment/tests/) | Implementation and output checks |

Keep the three top-level source trees together. The shared experiment target compiles source files from both model trees.

## Build and self-check

The shared solver requires CMake 3.16 or newer and a C++17 compiler with OpenMP support. It uses the FFT implementation included in the repository. The batch commands below use Windows PowerShell and MinGW. Python 3.8 or newer is used for experiment orchestration and summaries, with NumPy required by the E9/E10 archive checks. The post-processing scripts were used with MATLAB R2026b.

Run the following commands from the repository root with the compiler and CMake on your PATH.

```sh
cmake -S experiment -B experiment/build/quickstart -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/quickstart --config Release --parallel
cmake -E chdir experiment/build/quickstart ctest -C Release --output-on-failure
```

In a MinGW shell, pass `-G "MinGW Makefiles"` on the first command and make `g++` and `mingw32-make` available on your PATH. The CTest target `shared_experiment_targets` runs the shared executable's self-check.

## Run the experiments on Windows

Before using the batch runner on a new machine, set the CMake, compiler, and make paths in `Build-LocalExperiment` in [`experiment/run_experiment.ps1`](experiment/run_experiment.ps1). The current defaults point to the original workstation. E9 and E10 also require `python.exe` on your PATH.

```powershell
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E1 -List
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E1 -Smoke
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E9 -Smoke
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E10 -Smoke
```

Use `-Experiment E<number>` for a full experiment and `-RunId <case-id>` to select an individual case. Select E9 and E10 explicitly. Their full runs use the original grid sizes and time horizons. Use `-Results <directory>` to choose a separate output directory. The default for full runs is `experiment/results/`. Smoke tests write to `experiment/build/smoke_literature/` by default.

| Experiment | Purpose |
| --- | --- |
| E1 | Time accuracy and spatial or reference checks for SS, NSS, and PFC |
| E2 | 100-step solver efficiency comparisons and an NSS penalty parameter scan |
| E3 | Long-time two-dimensional random coarsening for SS and NSS |
| E4 | Three-dimensional random coarsening for NSS |
| E5 | Two-dimensional PFC single-seed crystal growth at two time-step sizes |
| E6 | Sensitivity of SS solver costs to the interfacial parameter |
| E7 | Three-dimensional growth of two differently oriented PFC crystal seeds |
| E8 | ADMM and ADMM-Search sweep counts under grid and time-step refinement |
| E9 | Mesh refinement of SS and PFC under a common absolute projected residual tolerance |
| E10 | Fixed versus adaptive ADMM relaxation on full trajectories and paired time steps |

[The experiment guide](experiment/README.md) describes the case parameters and output formats. The main E8 comparisons stop at a normalized residual of `1e-8`, using the maintained Fourier coefficients for the quadratic term. E9 uses a threshold of `1e-6` for the unnormalized projected optimality residual recomputed from the grid array, with independent verification costs recorded separately. E10 uses the normalized `1e-8` stopping rule and reports wall-clock and process CPU time in separate columns.

## Plot completed runs

The experiment scripts generate CSV histories, reports, and case-dependent snapshots on your machine. For E8, run `python experiment/summarize_e8.py` after the full E8 batch to build the summary used by its figure. Then open MATLAB in the repository root and call the functions for the studies you have completed.

```matlab
addpath('experiment/matlab')
plot_experiments('experiment/results')
plot_e8_mesh_residuals('experiment/results')
plot_e9_absolute_residuals('experiment/results')
plot_e10_relaxation_ablation('experiment/results')
```

Use the same results directory for running, summarizing, and plotting. The E8–E10 plotters write vector PDFs to their experiment subdirectories. To view a short check from the Windows quick start, run `plot_experiments('experiment/build/smoke_literature')`. The historical `plot_e1_spatial_accuracy` script requires the original local archives.

## Long runs on Slurm

The E3 script submits one array task for SS and one for NSS. E4 uses a separate three-dimensional driver. Submit from the repository root on a Linux system with Slurm and a C++17/OpenMP toolchain.

```sh
cmake -S experiment -B experiment/build/mbe-e3-linux -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/mbe-e3-linux --parallel
sbatch experiment/slurm/run.slurm

bash experiment/slurm/build_e4.sh
sbatch experiment/slurm/run_2.slurm smoke
```

For the full E4 trajectory, submit `experiment/slurm/run_2.slurm` without the `smoke` argument. Select a partition available on your cluster. The E4 job script defaults to `amd_512`. Both scripts use compatible saved checkpoints when continuing a run.

## Generated files

The Git ignore rules keep generated PDFs, CSVs, field arrays, build artifacts, and local result directories out of source commits. Run the corresponding benchmark to generate its data before plotting from a fresh checkout.
