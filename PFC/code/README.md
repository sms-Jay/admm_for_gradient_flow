# PFC solvers

Each subdirectory builds one standalone periodic PFC application. The two
second-order applications start with BE, then use stabilized BDF2. The
first-order applications use BE throughout.

| Directory | Executable |
| --- | --- |
| 2d_order1 | pfc2d |
| 2d_order2 | pfc2d_order2 |
| 3d_order1 | pfc3d |
| 3d_order2 | pfc3d_order2 |

Build and run from the repository root in PowerShell with CMake and MinGW.

~~~powershell
$src = "PFC/code/2d_order2"
$build = "$src/build/secadmm"
cmake -S $src -B $build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build $build -j 2
ctest --test-dir $build --output-on-failure
$out = "$build/example"
& "$build/pfc2d_order2.exe" --method SECADMM --output $out --nx 8 --ny 6 --lx 8 --ly 6 --tau 0.125 --T 0.5 --opt_atol 1e-8 --opt_rtol 0 --stop_after 2
& "$build/pfc2d_order2.exe" --method SECADMM --output $out --nx 8 --ny 6 --lx 8 --ly 6 --tau 0.125 --T 0.5 --opt_atol 1e-8 --opt_rtol 0 --resume true
~~~

Use a fresh output directory per method and case. The command line also
accepts a configuration file via `--config filename`. Later flags override
individual settings. Existing `ADMM`, `ADMM_J` and `PSD` remain available.
BCC growth in `3d_order2` requires an ADMM-family solver.

* `PADMM` fixes the shift for each solve and carries the original multiplier
  across time steps. The first multiplier is zero.
* `SECADMM` uses extrapolation and a safeguarded secant update.
  It recovers the multiplier implicitly from the current shift, density
  and right-hand-side correction. Only the original field has a fixed mean.
  SecADMM starts with a zero multiplier and then extrapolates from two or
  three accepted densities on a uniform time grid. A step accepted at
  sweep zero also advances the history.

The common shifted solve lives in `SecADMMSolver.h` and `PFCSecantDriver.h`.
The latter takes its quadratic symbol, Fourier right-hand side and fixed
mean directly from the current `StepTarget`. Each linear solve costs one
scalar forward and one inverse FFT. The zero mode is set separately.

Ordinary runs evaluate the projected optimality residual on the real grid.
The threshold is `opt_atol + opt_rtol * r0`. Set `opt_rtol=0` for an absolute
test. The E7 BCC configurations retain the growth-specific spectral
representation and threshold `opt_atol + opt_rtol * max(1, r0)`. The driver
rechecks the original residual, mass, energy certificate and finiteness of
the physical equation residual before accepting. A split residual is
never a substitute for these checks.

`shift_stats.csv` separates Fourier counts for the linear updates, residual
checks and acceptance. Counts exclude time-step assembly. Timings ending
in `_s` are in seconds. `prox_and_reduction_s` includes the fused secant
reduction even when the forecast skips the first nonlinear solve.
`prediction_degree` is 0, 1 or 2 for no forecast, a two-level forecast or a
three-level forecast. `internal_spectrum` identifies the growth convention.
The checkpoint contains only accepted states. Its signature includes the
time step and solver. Resume uses the original configuration and restores
the multiplier for PADMM or the density history for the secant methods.
