# E13, E15 and E20. SecADMM trajectories with finite stopping

Run the commands below from the repository root with Python 3.10+, NumPy,
CMake, MinGW and OpenMP. Use a fresh results root for new measurements.
The scripts never overwrite an existing run. For a different location,
supply --out for each suite or control directory, --in-dir for pair.py,
and the parent of E13 and E15 as the positional argument to summarize.py.
On Linux omit the MinGW generator and pass the executable without its
.exe extension via --exe.

~~~powershell
cmake -S experiment -B experiment/build/extension -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/extension --parallel 4
ctest --test-dir experiment/build/extension --output-on-failure

python experiment/secadmm/evolution/run.py E13 --normalized --threads 2 --jobs 4
python experiment/secadmm/evolution/run.py E13 --normalized --threads 2 --jobs 2 --tol 1e-9 --only PFC --out experiment/results/normalized/E13/controls9
python experiment/secadmm/evolution/run.py E13 --normalized --threads 2 --jobs 1 --tol 1e-10 --only PFC_N128_S100_tight --out experiment/results/normalized/E13/controls10

python experiment/secadmm/evolution/run.py E15 --normalized --threads 3 --jobs 2
python experiment/secadmm/evolution/run.py E15 --normalized --threads 3 --jobs 1 --length 5000 --only NSS2
python experiment/secadmm/evolution/run.py E15 --normalized --smooth --threads 1 --jobs 2
python experiment/secadmm/evolution/run.py E15 --normalized --smooth --threads 1 --jobs 1 --only PFC --tol 1e-10

cmake -S experiment/secadmm/evolution -B experiment/build/extensionPair -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/extensionPair --parallel 4
python experiment/secadmm/evolution/pair.py --normalized
~~~

Add `--plan` to a `run.py` command to list cases, tolerances and output
paths without invoking the solver. For an initial check use
`--only SS_N64_S100` with E13. Use `--resume`
to skip already completed cases with matching arguments and binary.
It does not repair or continue a partially written case.

## Recheck the records and redraw without solving

~~~powershell
python experiment/secadmm/evolution/summarize.py --normalized
python experiment/secadmm/evolution/pair.py --normalized --check
matlab -batch "addpath('experiment/matlab'); plot_evolution_studies"
~~~

The results folders are `experiment/results/normalized/E13` and
`experiment/results/normalized/E15`. To audit the earlier absolute grid
runs separately, pass `--absolute` to the Python tools. Their defaults
then point to `experiment/results/E13` and `experiment/results/E15`.
Each case has a record.json with the exact arguments, executable digest,
wall time and exit code. The shared driver retains study=E12 for its
existing instrumentation. The role field identifies E13 or E15.
At each time step the solver stops at the first iteration satisfying
`R_h(k) = ||r_h(k)||_h / max(1, ||r_h(0)||_h) <= 1e-8`. The numerator
is the norm of the projected gradient. The solver uses its maintained
Fourier coefficients for the linear part and grid values for the
nonlinear term. The residual reconstructed from the returned grid
array is a separate diagnostic. Tighter controls change only the
tolerance. The initial guess is checked before the first update.
The cap is 160 iterations per time level. The driver also checks mass
for PFC, finiteness of the evolution residual and the energy inequality.

The raw CSV files in data/ include time_history.csv, iteration_history.csv,
balance.csv, e11_steps.csv and profile.csv.
For the unforced schemes the recorded certificate is the physical (BE)
or modified (BDF2) energy change plus the recorded dissipation minus
the signed residual work. The check uses a floating-point allowance.
A pass alone does not imply exact monotonicity. The binary field stream
begins with PFFLD01 and two little-endian int32 dimensions. Each frame
stores int32 step, float64 time and float64 values in x-major order with
y contiguous. The postprocessor independently reconstructs the energy,
mean and endpoint fields. It checks every first crossing and balance.

Each analysis/ directory contains statistics.csv, blocks.csv (successive
100-level intervals), levels/ (including the running maximum), and frames.csv.
The median uses midpoint interpolation and the 95th percentile uses the
order statistic at ceil(0.95 n). Runs of zero iterations include both
endpoints. Ties use the earliest run. Mass drift equals mean drift times
domain area. Total FFTs include grid checks and acceptance. Total solver
seconds include assembly, iterations and both checks. Process wall time
also includes output. Concurrent trajectory times cannot establish
speedups. In normalized runs the FFT count for an accepted step with
`k` iterations is `4*k + 6` plus one at BE startup, four for verification
at acceptance and, for PFC, four (BE) or six (BDF2) metric transforms.

## E13

The smooth cases in ../cases.json use periodic cell centers on (0,2 pi)^2,
mobility one, BE followed by stabilized BDF2 with sigma=1/8.
The MBE profile is 0.1 [sin(3x) sin(2y) + sin(5x) sin(5y)].
SS uses epsilon_m=0.03 with T=1 and NSS uses epsilon_m=0.02
with T=0.4 for each beta in {1,2}. Each uses 100, 200 and 400 steps
at N=64,128,256. PFC uses -0.35 + 0.1 cos(x) cos(y), epsilon=0.35,
T=12.5, with 100, 200, 400 and 800 steps at N=32,64,128,256.
The PFC controls repeat the 16 trajectories at 1e-9 and the case
N=128 with 100 steps at 1e-10. The analysis directory
also contains pfc_max.tex, pfc_statistics.tex, mbe_statistics.tex,
control_statistics.csv and tolerance_pairs.csv.

## E15

SS and NSS (beta=2) use the existing random coarsening setup on
(0,12.8)^2, N=256, independent uniform samples on [-0.05,0.05], seed
2026. Both use a time step size of 0.01. The rough-data BE guess is
the initial mean. The predictor omits the random initial field.
The PFC single seed uses the physical grid 256 by 266, box dimensions
72.55197456936871 by 75.39822368615503, epsilon=0.325 and unit time
step size. Each run has 1000 steps. The additional 5000-step NSS
run starts from the same seed. The iteration, energy and integrated
mass plots use the longer NSS run. The field snapshots use the first
1000 steps of each model.
Separate smooth/ runs use E13 profiles with N=128 and the largest
E13 time step size for each model. These trajectories distinguish
the smooth-data experiment from the rough physical examples. The
smooth PFC control uses 1e-10 to check the zero-iteration tail.

The paired/ directory records 15 BDF2 problems per physical trajectory.
The replay advances using SecADMM and freezes the problems at levels
2, 10, 50, 250, 750 and all multiples of 100 through 1000.
Two fresh solves start from the same preceding field. Both keep
the secant update. One uses the prescribed history prediction and
one uses a zero initial multiplier. Neither candidate changes the
reference trajectory. In normalized mode, `initial`, `first` and
`final` store the values of `R_h` at initialization, after the first
update (if any), and at acceptance. The paired records include the
normalizing denominator. The final column of summary.csv compares
the independently replayed trajectory and the original final field.

## E20

The main SS coarsening run uses 512 × 512 cells on a periodic square of
side 12.8. The initial heights are uniform on [-0.05,0.05], with seed
2026. The solver starts the BE iteration at the sample mean and uses
stabilized BDF2 thereafter. We use epsilon_m = 0.03, unit mobility,
sigma = 1/8 and dt = 0.01 up to T = 1000 (100,000 steps). The stopping
test is the maintained normalized projected gradient `R_h <= 1e-8`
at every level, including BE. The iteration cap is 20,000.

The raw records are under
`experiment/results/E20/SS_N512_S100000_normalized/data`. The audit
compares the initial array with the original 512 × 512 random SS field.
Its SHA-256 digest is
`71368c7a7f3810e3c52795bf13c50b632d204bf07687e2f4d30005fb732a7a6d`
over the first array of little-endian doubles in `fields.bin`, starting
at byte offset 27. The evolution starts at time zero.

For a new calculation use the solver built above. Existing output
directories must be kept separate. Omit this command when using saved data.

~~~powershell
python -B experiment/secadmm/evolution/run.py E20 --grid 512 --normalized --threads 8 --jobs 1
~~~

After the run completes, audit and plot its records from the project root.

~~~powershell
python -B experiment/secadmm/evolution/check_ss_long.py --grid 512 --normalized
matlab -batch "addpath('experiment/secadmm/evolution'); plot_ss_long('normalized')"
~~~

In `experiment/results/E20/analysis_N512`, `summary.csv` and `blocks.csv`
report full-run and 100-step statistics. `frames.csv` checks the 34 saved
fields, including BDF2 histories near times 500 and 1000. The independent
grid stencil is a diagnostic. `ss_long.pdf` shows the six fields at
t = 0, 10, 50, 100, 400 and 1000 on one color scale. Every grid cell is
drawn as a vector polygon. The statistics and diagnostic plots are
`ss_statistics.pdf` and `ss_long_diagnostics.pdf`. They include the absolute
mass change relative to the initial field.

For a smaller plotting session, run
`plot_ss_long([],[],[],'statistics')` or replace `statistics` with
`diagnostics` or `fields`. Exporting all six fields requires more memory
than plotting the time series.
The two log-log fits in `ss_statistics.pdf` give equal weight to all
39,001 time levels on [10,400], including both endpoints. The other
panels show the full run to T = 1000.
`ss_power_laws.csv` gives the prefactor, exponent and R² in log coordinates.
Only the physical energy and roughness are fitted. The dash-dotted lines
have prescribed slopes of -1/3 and 1/3 and are offset for visibility.

The 256 × 256 archives end at T = 500. The following checks are read-only.
The short self-test reads the 1000-step E15 run. To redraw archived data
without replacing any earlier figures, pass `'normalized256'` or
`'absolute'` to MATLAB and specify a separate output directory.

~~~powershell
python -B experiment/secadmm/evolution/check_ss_long.py --grid 256 --normalized --check-only
python -B experiment/secadmm/evolution/check_ss_long.py --grid 256 --absolute --check-only
python -B experiment/secadmm/evolution/check_ss_long.py --self-test --normalized
matlab -batch "addpath('experiment/secadmm/evolution'); plot_ss_long('normalized256',[],'experiment/build/ss256_preview')"
~~~
