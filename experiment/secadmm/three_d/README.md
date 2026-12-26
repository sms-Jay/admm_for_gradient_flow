# Three-dimensional PFC

## E16

Run from the repository root with CMake, a C++17 compiler with OpenMP,
Python and NumPy. The example uses MinGW on Windows. On Linux omit the
generator and use the local Release build. The first BDF2 comparison uses
`experiment/results/normalized/E16/frozen`. Choose a fresh E16 root
with `--out PATH` when repeating the timing batch. For the MBE batch,
pass `--out PATH/mbe`. Never mix these results with the archived
absolute-tolerance comparisons under `experiment/results/E16`.

```powershell
cmake -S experiment/secadmm/three_d -B experiment/build/extension3d -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/extension3d --parallel 4
ctest --test-dir experiment/build/extension3d --output-on-failure
python experiment/secadmm/three_d/run.py frozen --threads 8
python experiment/secadmm/three_d/run.py check-frozen
```

After running the [MBE batch](mbe/README.md) and checking both sets of
records, run `python experiment/secadmm/three_d/run.py combine` to create
`experiment/results/normalized/E16/combined.csv` and the compact table
`combined.tex`. Use the same `--out PATH` with `check-frozen` and
`combine` if a different E16 root was selected.
This reads existing summaries only. The MBE and PFC drivers each use their
native FFT backend. Compare solvers within each model and grid.

## Smooth first BDF2 step

Use the cell centers of the periodic cube (0,2π)³ and the initial density
−0.35 + 0.1 cos(x) cos(y) cos(z). Set ε=0.35, mobility 1, τ=1/8,
σ=1/8, ρ=1. A separate ADMM run with zero initial multiplier supplies
one BE field per mesh. At each step, set R_h(k) = ||r_k||_h / max(1, ||r_0||_h).
The BE startup uses R_h ≤ 10⁻¹⁰ with maintained Fourier coefficients for
the quadratic term. Save both accepted history arrays once. The raw binary
files store little-endian doubles in (x,y,z) order, z contiguous.

All three methods start BDF2 from the same BE field. ADMM resets its
multiplier to zero. SecADMM uses the linear extrapolation of the two fields.
PSD uses Q plus three times the previous mean square times the identity.
The three methods share the existing native 3D step target, CCFD symbols,
FFT, BE/BDF2 assembly and verification. This driver recomputes the
projected optimality residual from the physical array after every iteration
of ADMM and PSD, exactly as the smooth-data SecADMM solver does. The
BDF2 test is R_h ≤ 10⁻⁸, including at iteration zero. The startup process
stores the common BDF2 initial residual norm in `initial_norm.txt`.
Each timed solve checks that norm at k=0. The native solver receives
the equivalent threshold 10⁻⁸ max(1, ||r_0||_h). Each warmup checks
ADMM and PSD against the production drivers to 10⁻¹² in the maximum norm.

Each grid uses one discarded run per method and three measured runs
in cyclic order, each in a separate process. An extra untimed assembly
activates the FFT plans and workers in each process. Timings include assembling
both history transforms, all iterations, all residual checks, and final
verification. They exclude input/output, startup, and preallocation. Peak
resident memory refers to the whole process before writing output, including
work arrays, FFT plans and the shared history. The FFT count is
2 + 2 + 4K + 3 for assembly, the initial test, K iterations, and the
final check. The normalized cost in the summary is in ns per K M log₂(M),
M=N³. It describes this implementation and machine only.

The frozen directory contains per-iteration CSVs, BE and first-repetition
fields and their SHA-256 digests, all runs (repeat 0 denotes startup or
warmup), a median summary, and a standalone `compact.tex` table fragment.
The table reports the median time, median peak resident memory and maximum
accepted R_h over three runs. The verification checks every first hit
and independently evaluates the residual from the first measured output
using NumPy and Parseval. The summaries store the reported grid norm and
its normalized value in `max_residual` and `max_R_h`. The separate
`first_numpy_residual` and `first_numpy_R_h` columns use the same
denominator and can differ due to FFT rounding.

## Archived short bicrystal evolution

This optional trajectory is separate from the normalized timing comparison.
It uses `experiment/results/E16/bcc`. For the archived data use
`python experiment/secadmm/three_d/run.py check-growth`. The MATLAB
entry point is `addpath('experiment/secadmm/three_d'); plot_e16`.
To regenerate only this short diagnostic, use `growth --out PATH`
with a fresh output root.

This trajectory uses the original physical setup in
`experiment/configs/pfc_growth/3d.cfg` on the 128³ grid, with SecADMM,
τ=0.5 and a shorter final time T=50. The relative tolerance is disabled
and the absolute threshold is 10⁻⁶. As in the original crystal-growth
driver, the quadratic part of the residual uses the maintained Fourier
coefficients. The output contains six accepted snapshots, the energy,
mass, residual and verification histories, and two intermediate checkpoints
for a separate evaluation of the returned physical-array residual at steps
50 and 75. A separate NumPy reconstruction checks the initial seed locations,
orientations and density field. This application uses four threads. Its elapsed time is
diagnostic and does not enter the frozen-problem comparison.

The full-box figure bcc_full.pdf shows the u=0 density isosurface and
the x=y density section at t=0,10,25,50. The second export bcc.pdf
shows t=0,10,50 in a common central viewing window. Both use only this
100-step trajectory. The volume fraction
where u is positive is a descriptive field statistic, not a phase fraction.

## E19

The paper follows two BCC seeds on a periodic cube of side 40 pi
with 128 cells per axis, epsilon = 0.35, mobility 1 and sigma = 1/8.
The 1000 steps of size 0.5 start with backward Euler and continue with
stabilized BDF2. The initial seed centers lie at one and two thirds of
the body diagonal. The second lattice is rotated by pi/8 around its
local z axis. The constraint uses the sampled initial mean.

To check the records and export MATLAB vector graphics from the project root:

```powershell
python -B experiment/secadmm/three_d/check_growth.py --normalized
matlab -batch "addpath('experiment/secadmm/three_d'); plot_e19('normalized')"
```

The audit reads `experiment/results/E19/normalized/bcc`. It checks
the recorded thresholds, FFT counts, startup and BDF2 history, the energy
inequality and the 13 saved fields. The four main views use t = 0, 100,
250 and 500 and a common density level of -0.30. The alternative views
use density zero and a common diagonal section. Neither density level is
an interface criterion. The main statistics include the integrated mass
drift, computed from the logged mean difference and independently by
compensated summation on the saved fields. See `fields_format.txt`
in the run directory for the unmodified binary layout.

The stopping rule uses opt_atol = 0 and opt_rtol = 1e-8. Only the projected
optimality gradient divided by max(1, initial norm) enters the convergence
test. The quadratic term uses the maintained Fourier coefficients. Mass
and energy checks are additional acceptance conditions.

An independent rerun requires an unused output path:

```powershell
$env:OMP_NUM_THREADS = '8'
$env:OMP_DYNAMIC = 'FALSE'
$target = 'experiment/build/bicrystal-new'
experiment/build/extension3d/pfc/pfc3d_order2.exe --config experiment/configs/pfc_growth/3d_secadmm_normalized.cfg --output "$target/bcc"
python -B experiment/secadmm/three_d/check_growth.py --normalized --source "$target/bcc" --out "$target/analysis"
matlab -batch "addpath('experiment/secadmm/three_d'); plot_e19('experiment/build/bicrystal-new/bcc')"
```
