# Frozen BDF2 problems

The archived CSV files in `experiment/results/normalized/frozen/` reproduce the continuation plot, the
SecADMM ablation and the paired solver tables. Run these commands from the
repository root with Python 3 and MATLAB R2026b installed.

```sh
cd experiment/secadmm/frozen
python summarize.py
```

The Python script checks first crossings and exports the numerical
tables. To generate the vector PDF in MATLAB from the repository root, run

    addpath('experiment/matlab'); plot_secadmm([], 'build/figures', 'continuation')

Do not run Python with assertions disabled.

## Optional fresh run

Use a C++17 compiler with OpenMP and CMake 3.16 or later. In
`experiment/secadmm/frozen`, use a fresh directory for each run.
On Windows with MinGW use the following commands.

```powershell
cmake -S . -B build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
.\build\frozen_problems.exe 16 build\smoke
.\build\frozen_problems.exe 128 fresh\N128
.\build\frozen_problems.exe 64 fresh\N64
.\build\frozen_problems.exe 256 fresh\N256
python summarize.py fresh
```

For the full table workflow, replace `fresh` in the four commands above
with `../../results/normalized/frozen` in a fresh working copy. This is
where `experiment/secadmm/reproduce.py` reads the three grid directories.

On Linux use the same sources and a single-configuration generator.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
./build/frozen_problems 16 build/smoke
./build/frozen_problems 128 fresh/N128
./build/frozen_problems 64 fresh/N64
./build/frozen_problems 256 fresh/N256
python3 summarize.py fresh
```

The executable refuses to overwrite a run. Complete the timed 128-grid run
on an otherwise idle machine. The 16-grid invocation exercises the same
paths with one measured repeat. It is excluded from the paper.
The driver uses the shared residual, predictor, nonlinear, FFT and time
discretization routines. CMake exposes the two control switches and the
offline continuation branch only in a generated copy of the private driver
in the build directory. The production source stays unchanged.

## Protocol

Each mesh has a new trajectory of 100 SecADMM steps, with one BE step
followed by 99 BDF2 steps. The periodic square has side 2 pi. The cell
centers carry the values of the initial functions below. The mobility is
one and sigma is 1/8.

| Model | epsilon | beta | time step size | initial profile |
| --- | ---: | ---: | ---: | --- |
| SS | 0.03 | — | 0.01 | 0.1 [sin(3x) sin(2y) + sin(5x) sin(5y)] |
| NSS1 | 0.02 | 1 | 0.004 | same as SS |
| NSS2 | 0.02 | 2 | 0.004 | same as SS |
| PFC | 0.35 | — | 0.125 | −0.35 + 0.1 cos(x) cos(y) |

The trajectory starts at the sampled profile with a zero multiplier. The
internal residual norm divided by the larger of one and its initial value
must be at most 1e−8. The second step predicts from two fields. Subsequent
steps use three fields. All histories used in the replays come from this
trajectory. They are separate from the single-step mesh table with its own
BE startup.

At steps 2, 50 and 100 the driver freezes the accepted history before
forming the next right-hand side. For each replay it restores the same
preceding field as the primal initial guess. The replays have no effect
on the trajectory. Every solve uses R_h = ||r_k||_h/max(1, ||r_0||_h)
with the internal quadratic term evaluated on the maintained spectrum.
The diagnostic columns `internal` and `grid` report unscaled norms.
During the 32-iteration continuation both are recorded at every iteration.
Timed runs reconstruct the grid norm once on acceptance.

* `N*/trajectory.csv` logs the original trajectory. `N*/continuation.csv`
  follows SecADMM through iteration 32, with no termination at a tolerance.
  The threshold flag marks a crossing only. No continuation state is
  accepted. The shaded range covers the last six iterations. Their median
  norms are in `tail_medians.csv`.
* `N128/replays.csv` reports solves that stop at the first
  R_h at most 1e−8, with a cap of 500 iterations. The 64 and 256 grids are
  used only for continuation, so their replay files contain just the header.
  All three solvers start from the same accepted history. ADMM starts with
  a zero multiplier and uses factors 1/2, 1 and 2 times a baseline penalty
  of one except for NSS2, which has baseline sqrt(17/8). A zero in the
  penalty column denotes an unused field for SecADMM and PSD.
* For SecADMM, S switches between the initial fixed parameter and the safeguarded
  secant update. P switches between the first proximal solve with zero
  multiplier and the extrapolated first auxiliary field. The quadratic
  shift and both reflections are retained in all four variants. The
  short table uses the order (S,P) = (0,0), (1,0), (0,1), (1,1).
  In the detailed table Clip and Tiny give the counts of interval
  projections and small-denominator freezes divided by the number of
  secant updates. A dash indicates no secant updates.
* Each SecADMM variant runs once for warm-up at each frozen problem, then
  five times in cyclic order. The reported milliseconds are the median
  of five sums over the three layers. The single-thread wall clock starts
  at right-hand-side assembly and ends after acceptance. It includes
  a final independent grid check. File output and construction
  of the solver are outside this interval. The `fft` column includes
  acceptance. Per-iteration independent checks are only enabled in
  the separate continuation.
* `ablation_summary.csv` and `paired_summary.csv` give the data for the
  tables. ADMM and PSD were run once for the paired iteration counts. Only
  the four SecADMM variants have repeated timings. Cross-platform changes
  in roundoff can shift crossings close to the tolerance.
