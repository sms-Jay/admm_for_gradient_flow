# SecADMM for convex splitting schemes of gradient flows

This repository accompanies *Mesh-Uniform Linear Convergence of a Secant-Based
ADMM for Convex Splitting Schemes of Gradient Flows* by Peng Jiang and Tiao Lu.

SecADMM is a secant-based alternating direction method of multipliers.
It solves the nonlinear minimization problem at each time step of a
convex splitting scheme. The C++ solvers cover molecular beam epitaxy
(MBE) with slope selection (SS) and without slope selection (NSS), and
the phase field crystal (PFC) equation. The benchmarks compare SecADMM
with standard ADMM and preconditioned steepest descent (PSD).

The spatial discretization uses periodic cell-centered finite differences.
Time integration uses backward Euler (BE) or the stabilized second-order
backward differentiation formula (BDF2) with a BE startup step.

| Goal | What you need |
| --- | --- |
| Build, run the tests or generate new measurements | This Git checkout and the tools below |
| Rebuild the manuscript tables and figures from the original measurements | The separate `SecADMM_code.zip` archive, if available. The measurements are excluded from Git. |

See the [reproduction guide](experiment/secadmm/README.md) for the stopping
criteria, the timing protocol and the full experiment commands.

## Repository layout

| Path | Contents |
| --- | --- |
| [`common/`](common/) | Shared SecADMM update and parameter safeguards |
| [`MBE/code/`](MBE/code/) | Two- and three-dimensional MBE solvers |
| [`PFC/code/`](PFC/code/) | Two- and three-dimensional PFC solvers |
| [`experiment/src/`](experiment/src/) and [`include/`](experiment/include/) | Shared C++ driver and solver interface |
| [`experiment/secadmm/`](experiment/secadmm/) | Paper cases, batch driver, mesh refinement, frozen problems and table generation |
| [`experiment/matlab/`](experiment/matlab/) | Post-processing and figure generation |
| [`experiment/scripts/`](experiment/scripts/) | Batch and summary tools for earlier experiments |
| [`experiment/slurm/`](experiment/slurm/) | Linux build helper and Slurm scripts for long simulations |
| [`experiment/tests/`](experiment/tests/) | Implementation and output checks |

Keep `common`, `MBE`, `PFC` and `experiment` in the same parent directory.

## Build and self-check

Use CMake 3.16 or newer and a C++17 compiler with OpenMP. The repository
includes the FFT implementation. Use Python 3.10 or newer for the paper
scripts and install NumPy before configuring CMake to enable the
independent numerical tests. The figures were generated with MATLAB R2026b.

Run the following commands from the repository root with the compiler and CMake on your PATH.

```sh
cmake -S experiment -B experiment/build/quickstart -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/quickstart --config Release --parallel 4
cmake -E chdir experiment/build/quickstart ctest -C Release --output-on-failure
```

In a MinGW shell, pass `-G "MinGW Makefiles"` on the first command and make `g++` and `mingw32-make` available on your PATH. The CTest target `shared_experiment_targets` runs the shared executable's self-check.

## Quick check on a 32 × 32 SS grid

After the single-configuration build above, run a small SS problem with
one shared BE history and one BDF2 solve per method. On Windows with
MinGW, run the following from the repository root. On Linux, omit `.exe`.

```powershell
python -B experiment/secadmm/mesh/mesh.py experiment/build/mesh-smoke --exe experiment/build/quickstart/phase_experiment.exe --smoke --fresh-be
```

The script verifies the shared history and the first threshold crossing
for ADMM and SecADMM. Inspect `experiment/build/mesh-smoke/mesh_pair.csv`
for the iteration counts and fitted residual factors. Use a fresh output
directory for each run. No archived data or MATLAB installation is needed.

## Manuscript experiments

| Study | Cases and instructions |
| --- | --- |
| Mesh and time step refinement | [First BDF2 step](experiment/secadmm/mesh/README.md) and [joint refinement at fixed final time](experiment/secadmm/evolution/README.md#e13) |
| Solver efficiency | [Six 100-step 2D benchmarks](experiment/secadmm/README.md#optional-new-measurements), [3D MBE](experiment/secadmm/three_d/mbe/README.md) and [3D PFC](experiment/secadmm/three_d/README.md#e16) |
| Growth of two PFC crystals | [1,000 steps on a 128³ grid to time 500](experiment/secadmm/three_d/README.md#e19) |
| SS film coarsening | [100,000 steps on a 512² grid to time 1,000](experiment/secadmm/evolution/README.md#e20) |

The main comparisons stop when the discrete norm of the projected gradient,
divided by the larger of one and its initial norm, is at most `1e-8`.
The shared BE histories for the fixed BDF2 comparisons use `1e-10`.
The [tolerance study](experiment/secadmm/tolerance/README.md) varies the
threshold. The [secant and prediction study](experiment/secadmm/secant_study/README.md)
compares variants on identical histories.

If you have the original measurements, extract `SecADMM_code.zip` into
a separate directory and follow the
[checks and MATLAB commands](experiment/secadmm/README.md#rebuild-from-the-supplied-data).
For a source-only checkout, follow the study links above to generate new
measurements before plotting. Timing results depend on the machine and build.

## Earlier experiments on Windows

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
| E5 | Two-dimensional PFC single-seed crystal growth at two time step sizes |
| E6 | Sensitivity of SS solver costs to the interfacial parameter |
| E7 | Three-dimensional growth of two differently oriented PFC crystal seeds |
| E8 | ADMM and ADMM-Search iteration counts under grid and time-step refinement |
| E9 | Mesh refinement of SS and PFC under a common absolute projected residual tolerance |
| E10 | Fixed versus adaptive ADMM relaxation on full trajectories and paired time steps |

[The experiment guide](experiment/README.md) describes the case parameters and output formats. The main E8 comparisons stop at a normalized residual of `1e-8`, using the maintained Fourier coefficients for the quadratic term. E9 uses a threshold of `1e-6` for the unnormalized projected optimality residual recomputed from the grid array, with independent verification costs recorded separately. E10 uses the normalized `1e-8` stopping rule and reports wall-clock and process CPU time in separate columns.

## Plot earlier experiments

The experiment scripts generate CSV histories, reports, and case-dependent snapshots on your machine. For E8, run `python experiment/scripts/summarize_e8.py` after the full E8 batch to build the summary used by its figure. Then open MATLAB in the repository root and call the functions for the studies you have completed.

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
