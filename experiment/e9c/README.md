# Successive inexact NSS solves (E9c)

Run from `experiment/` with Python 3.9+, CMake, a C++17 compiler and OpenMP.
The separate executable uses the same CCFD, proximal, FFT and line search
implementations as the single-step study. The existing experiment target,
its source fingerprint and all earlier archives are unchanged.

```powershell
cmake -S e9c -B build/e9c -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build/e9c --parallel 6
python -B scripts/run_e9c.py --jobs 4
```

The default destination is `results/E9c`. Existing raw runs are never replaced.
For a fresh batch choose another directory with `--results`. On Linux omit
`-G "MinGW Makefiles"`. Each case uses four threads. Lower `--jobs` on a smaller
machine. Independent parallel reductions may differ in the last few bits.

To rebuild the CSV summaries, audit the archive (requires NumPy), and
export the figure in MATLAB without rerunning trajectories, use

```powershell
python -B scripts/run_e9c.py --phase summarize
python -B tests/verify_e9c.py
matlab -batch "addpath('matlab'); plot_nss_mesh([], [], 'E9c')"
```

The matrix in `configs/e9c.json` gives 20 independent trajectories. Each uses
one BE and 99 BDF2 steps with the same absolute tolerance of 1e-6. Both
strategies start with a zero multiplier. Thereafter Reset clears it and
Reuse keeps the previous accepted multiplier, irrespective of the split
residual. The candidate for sweep zero is the preceding accepted grid field.
The first sweep, if needed, is unrelaxed. ADMM_J denotes ADMM-Search.

`E9c_steps.csv` contains one row per time step and `E9c_summary.csv` one per
trajectory. The maximum and mean include the BE solve. `FFT_count` is the sum
of the solver's transform count and the verification count. The latter is
two transforms per test, including sweep zero. Each case directory in
`runs/` contains the case settings, executable hash, and three logs

* `steps.csv` records accepted counts, final residuals and multiplier norms.
* `absolute_history.csv` records the independently transformed grid residual
  used for stopping at each sweep, alongside the internal spectral residual.
* `iteration_history.csv` includes the normalized diagnostic and the actual
  relaxation parameter for each update.

The summary command checks that the first grid residual at or below the
threshold is precisely the accepted one. The NumPy audit also reconstructs
the initial residuals on all grids and checks the first three steps on the
coarsest grid using the logged relaxation parameters.
