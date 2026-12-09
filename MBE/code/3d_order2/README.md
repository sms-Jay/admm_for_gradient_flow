# Three-dimensional second-order MBE solver

This directory implements fixed-step stabilized BDF2 convex splitting for SS
and NSS. Its spatial grid, nonlinear proximal map, line-search kernels,
initial conditions and backward-Euler startup use the unchanged sources in
`../3d_order1`. The BDF2 objective, Fourier inverse and time loop live here.
The lifted gradient still has six components, each scaled by `1/sqrt(2)`.

Build from the workspace root in the VS Code PowerShell terminal:

```powershell
cmake -S MBE/code/3d_order2 -B MBE/build/3d_order2 -G "MinGW Makefiles" -DCMAKE_CXX_COMPILER=H:/MinGW/mingw64/bin/g++.exe
cmake --build MBE/build/3d_order2 -j 16
```

Run a small case manually:

```powershell
MBE/build/3d_order2/mbe3d_order2.exe --config MBE/code/3d_order2/config.cfg --output MBE/doc/3d_order2/results/demo
```

Use `--model NSS --beta 2` for the no-slope-selection model, and
`--method ADMM`, `ADMM_J`, or `PSD`. `ADMM_J` performs the bounded
objective line search after the first ordinary ADMM sweep of each BDF2 step.
`--source mms_semidiscrete --initial_condition mms` enables a manufactured
solution `u(t)=cos(t)u(0)`. For the spatial study,
`--source mms_stationary_continuous --initial_condition mms` uses the
time-independent exact field `sin(x)sin(y)sin(z)` with an analytical
continuous source. Use a fresh output directory for each run.
`--resume true` restores the two accepted time levels and ADMM state from
`checkpoint.bin` with identical parameters.

The physical step is `tau`; `s=mobility*tau`. The shared BDF2 target uses
`a0=3/(2s)`, `a4=epsilon^2+sigma*c^2*s`,
`c=1` for SS and `c=beta` for NSS. Its scaled right-hand side includes
`tau*source`. The first physical step uses the first-order convex split.

Output files:

- `config_used.cfg`: resolved numerical parameters.
- `diagnostics.csv`: physical and modified energies, energy certificate,
  mean recurrence defect, equation and split residuals, iterations, FFT
  transforms, timing, and MMS error.
- `inner_history.csv`: selected physical step's inner convergence data.
- `fields.bin`: compact snapshots at the initial and final time, plus
  optional `snapshot_every` intervals. MATLAB reads it with
  `matlab/read_order2_fields.m`.
- `checkpoint.bin`: two accepted fields and optional ADMM warm state.

The initial row has undefined modified energy. The startup row has modified
energy but no BDF2 certificate. C++ writes data; MATLAB only reads and plots.
The default `stabilization_sigma=0.125` satisfies the energy estimate.

Run the small deterministic checks with `ctest --test-dir MBE/build/3d_order2
--output-on-failure`.

## Selected numerical experiments

Open the workspace root in VS Code and choose **Terminal → Run Task**:

1. `MBE 3D order2: list experiments` shows the declared cases.
2. `MBE 3D order2: run C++ experiments` asks for `accuracy`,
   `coarsening`, `efficiency`, or `all`, then `SS`, `NSS`, or `all`.
   It builds the C++ executable and runs that selection with 16 threads.
3. `MBE 3D order2: plot saved results` invokes MATLAB R2026b after the
   numerical runs. It writes available `accuracy.pdf`, `coarsening.pdf`,
   `efficiency.pdf`, and `results.txt` under `MBE/doc/3d_order2/results/SS` and
   `MBE/doc/3d_order2/results/NSS`.

The C++ batch reuses completed cases and resumes interrupted cases from their
two-level checkpoints. `experiments/manifest.ps1` lists all parameters;
`MBE/doc/3d_order2/results/plan.csv` is the corresponding machine-readable plan. Raw runs
remain in `MBE/doc/3d_order2/results/runs` so they can be inspected or resumed. The smoke
task uses `MBE/doc/3d_order2/checks/smoke_suite` without touching formal results.
The comparison fixes `rho=1` for SS and `rho=2` for NSS, inherited as
candidate values from the one-step studies; no BDF2 optimum is asserted.

Equivalent manual batch command from the workspace root:

```powershell
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File MBE/code/3d_order2/experiments/run_experiment.ps1 -Category accuracy -Model SS
```

## Verification record

The deterministic test passed for SS and NSS with all three solvers. It checks
the target directional derivative, the nonzero-mean source zero mode, and
agreement on a frozen step. A short semidiscrete MMS run at `T=0.2`, fixed
`8^3` grid, gave SS errors `0.0109855, 0.0030059, 0.0007584` at
`tau=0.1, 0.05, 0.025`. NSS errors were `0.0011596, 0.0003455,
0.0000922` at `tau=0.025, 0.0125, 0.00625`; these finer steps show the
approach to second order. These are short validation runs, not a full
parameter study.
