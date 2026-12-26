# Frozen BDF2 problems at nine normalized tolerances

Run the following commands from the repository root with Python 3.10 or
newer, NumPy and a C++17 compiler with OpenMP. Use a new output directory
for each batch. The commands below assume the Windows MinGW generator.

~~~powershell
cmake -S experiment/secadmm/tolerance -B experiment/build/normalizedTol -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/normalizedTol --parallel 4
python experiment/secadmm/tolerance/run.py generate --threads 4 --jobs 2
python experiment/secadmm/tolerance/run.py compare --threads 4
python experiment/secadmm/tolerance/analyze.py
python experiment/secadmm/paper_tables.py --only E14
~~~

If the original normalized SecADMM trajectories are available, replace
the generate and compare commands above with a single command.

    python experiment/secadmm/tolerance/run.py compare --source experiment/results/E14

This copies only the 48 frozen arrays of three fields each, generation
metadata, parameters and trajectory logs. The comparison checks the
SHA-256 digests and generation parameters. It records the generation
and replay binaries separately. The older tolerance comparisons are
never used. Both stages use four threads by default.

On Linux, omit the generator option and pass the path to the executable
without the .exe suffix via --exe to both calls to run.py. To check just
one problem family, pass --only SS_64 and the same fresh --out directory
to both stages, then give analyze.py that directory followed by --smoke.
For the full study the default root is experiment/results/normalized/E14. From the
repository root in MATLAB, run

~~~matlab
addpath('experiment/matlab')
plot_tolerances
~~~

Only run.py launches the C++ solver. The two analysis commands
and the MATLAB function use the saved records. MATLAB writes vector
PDFs in figures/. The main plot, tolerances_common.pdf, shows SecADMM on the
first BDF2 step for the tolerances reached on all problems by all solvers.
In tolerances.pdf, curves extend to the last attained tolerance. The companion plot
residuals_mesh.pdf overlays all four grids for SecADMM through iteration 20
or the end of each record, whichever comes first. In tolerances_all.pdf,
F marks a missing first hit. In residuals_all.pdf, every recorded positive
normalized residual appears, including the initial one. Each of the latter two
PDFs contains one page per model, with rows for grids and columns for time
levels. Coincident points use nested symbols.

## Problems and observations

Each reference trajectory has one BE step and 99 stabilized BDF2 steps.
It uses SecADMM with its internal normalized criterion at 1e-8. Each N is
64, 128, 256 or 512. On the periodic square of side 2 pi the mobility is
one, the stabilization coefficient is 1/8 and the forcing vanishes.

| Case | Initial grid samples | Epsilon | Time step size | ADMM penalty |
| --- | --- | ---: | ---: | ---: |
| SS | 0.1[sin(3x)sin(2y) + sin(5x)sin(5y)] | 0.03 | 0.01 | 1 |
| NSS with beta = 1 | same as SS | 0.02 | 0.004 | 1 |
| NSS with beta = 2 | same as SS | 0.02 | 0.004 | sqrt(17/8) |
| PFC | -0.35 + 0.1 cos(x)cos(y) | 0.35 | 0.125 | 1 |

For each model and grid, 2.bin, 50.bin and 100.bin freeze the input at
the indicated step. Each file contains three consecutive N-by-N arrays
of native doubles in the order most recent to oldest, with y varying
fastest. The third array at step 2 is a placeholder. Only the first two
fields determine the BDF2 equations. The oldest field contributes to the
SecADMM prediction from step 3 onwards. The three solvers start from the
same last field. ADMM starts with zero multiplier. Solver order rotates
across the three levels. A replay never changes the reference trajectory.

For each replay, iteration_history.csv records the production R_h, its
denominator scale, and two absolute norms. The grid column
uses a fresh transform of the grid array. The internal column uses the
maintained coefficients for the quadratic term. Both use the discrete
volume-weighted L2 norm of the projected gradient. The PFC zero mode is
removed. R_h equals internal divided by max(1, internal at k=0).
We stop when R_h is at most 1e-10 or after 160 iterations.
The grid check is diagnostic only.
The state at k=0 participates in every threshold check.

## Summary files and interpretation

* histories.csv combines all 144 logged series. initial_checks.csv records
  SHA-256 digests, the shared initial norms and an independent stencil
  evaluation at k=0. The stabilization term cancels there. Only the PFC
  inverse Laplacian uses a transform in this second evaluation. The two
  arithmetic paths can differ near the roundoff floor.
* first_hits.csv extracts the first index with R_h at most 10^(-p),
  for p from 2 through 10. Empty counts or costs denote a failure to reach
  that tolerance during this particular replay. The final index, residual
  and solver termination reason remain available separately. A first hit
  is a residual crossing, with no new energy acceptance test at the looser
  thresholds. grid_trends.csv reports the spread across N only when all four
  grids reached the target.
* matched_costs.csv sums over problems on which all three methods reached
  the specified threshold. It reports the sample size and counts immediate
  acceptance separately. The solver total includes assembly and stops at
  the residual check, before certification and file output. Its FFT count
  is 7+4k. Independent grid checks add 2(k+1) FFTs. The manuscript table
  uses solver_fft, excluding the extra grid checks. The two time columns
  are disjoint and total_seconds includes both. Times come from one
  continuation per problem and method. These are diagnostic observations
  and do not establish timing speedups.
* rates.csv uses an uninterrupted interval starting at k=1. The final six
  positive normalized residuals define a possible plateau if their largest value
  is at most twice their smallest. The cutoff is 1e-10, raised to ten times
  the median of those six values for such a plateau. We end the fitting
  interval just before the first value at or below the cutoff, the first
  nonfinite value, or the first discrepancy between the grid and internal
  norms exceeding 10 percent of the internal norm. The curve may increase
  inside the interval. We fit log(R_h) on k with an intercept if there
  are at least three points and the net decrease spans at least a decade.
  A negative fitted slope b gives the empirical factor exp(b). The fit is
  descriptive. It does not estimate a rigorous envelope constant. A second
  regression of the first-hit index on p uses only hits in the same
  interval, with at least three distinct exponents and varying counts.
  Unavailable estimates are blank. Neither fit changes the first hits,
  including any crossing close to a numerical plateau.
