# Frozen-history ablations and same-output diagnostics

All four settings retain the same quadratic transfer, proximal solve and
linear system. Only the secant and history-prediction switches differ.
Use a C++17 compiler with OpenMP and an extended-precision long double
(at least 64 significand bits), Python 3.10+ and MATLAB. The measured
runs used GNU C++ on Windows, Release mode. Run from the repository root.

## Rebuild tables and figures from the archived measurements

```powershell
python experiment/secadmm/secant_study/summarize.py
matlab -batch "addpath('experiment/secadmm/secant_study'); plot_secant"
```

The default results directory is `experiment/results/normalized/E17`. The two
input CSV files are `paired.csv` and `oracle.csv`. The script checks the
SHA-256 hashes of the fixed problems under `experiment/results/normalized/E14`
against `E17/histories.sha256` before writing the tables. Every selected
problem uses the original binary64 fields in the order last, older,
third, each of size N by N, with the second index contiguous. Each
parameter file identifies the model and the original time discretization.

## Independently repeat the paired solves and the offline check

Choose an unused output directory. No original history file is overwritten.

```powershell
cmake -S experiment/secadmm/secant_study -B experiment/build/pairedSec -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/pairedSec -j 4
$env:OMP_NUM_THREADS='1'
$env:OMP_DYNAMIC='FALSE'
$env:OMP_WAIT_POLICY='PASSIVE'
experiment/build/pairedSec/secant_study.exe experiment/results/normalized/E14 experiment/results/normalized/E17_new/paired.csv
experiment/build/pairedSec/secant_oracle.exe experiment/results/normalized/E14 experiment/results/normalized/E17_new/oracle.csv
python experiment/secadmm/secant_study/summarize.py --out experiment/results/normalized/E17_new
matlab -batch "addpath('experiment/secadmm/secant_study'); plot_secant('experiment/results/normalized/E17_new')"
```

On Linux use the default compiler generator, omit `.exe` and set the
equivalent OpenMP environment variables. The offline target checks the
long-double precision at compile time.

## Definitions

* For SS, NSS with beta 1 and 2, and PFC, use N = 64, 128, 256 and
  j = 2, 50, 100. All settings read the same frozen arrays and start
  from the same primal field. With prediction disabled the initial
  multiplier is zero. Prediction changes the first nonlinear output.
  Without the secant fit the initial splitting parameter remains fixed.
  Acceptance requires the normalized projected gradient R_h <= 1e-8,
  with the same energy and mass checks in all settings. The grid norm
  recomputed on acceptance is a diagnostic. The `scale` column holds
  max(1, ||r_0||_h) for the current solve.
* In paired.csv, setting = secant + 2 predictor. Repeat 0 is a warm-up.
  Each of the four measured repeats rotates the order at each problem.
  The reported time is the median of the four sums over frozen problems.
  The single-thread timer includes assembly through acceptance and the
  final grid check. It excludes object construction, file I/O and
  all offline work. Aggregate medians are taken after summing. Times in
  this diagnostic batch should only be compared within that batch.
* For N = 64 use the full method on each of the 12 fixed problems.
  Build a separate 32-iteration continuation for diagnosis. No offline
  estimate or ideal parameter enters the measured iteration. An active
  row in oracle.csv records the output v^(k+1) for 0 <= k < first,
  where first is the actual iteration count at R_h <= 1e-8. The other rows
  are retained to check late roundoff and denominator safeguards.
* For each frozen system, take its assembled physical right-hand side b,
  diagonal q and prescribed PFC mean as input. Starting from the continued
  field, use projected residual corrections with preconditioner Q+s B*B
  in extended precision. The scalar s is half the sum of the observed
  upper and global lower Hessian bounds. The residual is evaluated by
  an independent long-double radix-two FFT (unscaled forward, inverse
  divided by N squared), periodic differences and the pointwise gradient.
  For PFC, project to zero mean and restore the prescribed mean of u.
  Stop below 2e-15 for MBE or 4e-14 for PFC. The printed norms are
  numerical checks, not directed-rounding certificates.
* On each fixed nonlinear output, compare the old and fitted parameters
  with the projected least-squares optimum computed using the corrected
  reference. The reported error is the weighted norm of
  E(s) = s (v-x*) - (f(v)-f(x*)). The reference_gap column records
  the change in x* between the continued and corrected fields.
  indicator = reference residual times sqrt(kappa/min(q)), excluding the
  PFC constant mode, follows from quadratic coercivity and monotonicity.
  Discard any fit rejected by the solver's small-denominator guard.
  Require ||v-x*|| > D, where D is the maximum of
  1e-12 sqrt(m |Omega|), 1e4 reference_gap and 1e4 indicator.
  Also require ||E(opt)|| > D for ratios. This excludes one PFC ratio
  at j=50 while retaining the parameter and absolute error comparison.
  If the initial guess passes, no update is counted.
* secant_steps.tex gives all 36 comparisons, secant_details.tex
  shows sums, averages, times and numbers of decreases, ties and
  increases with the secant update, and secant_ablation.tex contains
  the four sums per model. In secant_oracle.tex the final two columns
  are median absolute distances to the projected optimum. The full
  statistics and frequency fractions are in the generated CSV files.
