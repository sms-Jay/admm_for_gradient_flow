# E16. Three-dimensional SS and NSS on a shared BDF2 problem

From the repository root use the same Release compiler and thread count as
in the three-dimensional PFC timing runs. Run one timing suite at a time.
The default output directory `experiment/results/normalized/E16/mbe` must
be new. Use `--out PATH/mbe` if the PFC batch uses `--out PATH`. Pass
`--check` to verify a saved batch without invoking the C++ solver.

~~~powershell
cmake -S experiment/secadmm/three_d/mbe -B experiment/build/extensionMbe -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/extensionMbe --parallel 4
python experiment/secadmm/three_d/mbe/run.py --threads 8
python experiment/secadmm/three_d/mbe/run.py --check
~~~

For each grid, use a periodic cube of side 2 pi and the cell-center samples

    u0 = 0.1 (sin(3x) sin(2y) cos(z) + sin(5x) sin(5y) cos(2z)).

Use mobility one and stabilization coefficient 1/8. For SS the parameter
epsilon_m is 0.03, the time step size is 0.01, and rho is 1. For NSS the
corresponding values are 0.02, 0.004 and sqrt(17/8), with beta=2.
Each solver reads identical u0 and u1 arrays. At each step the stopping
quantity is R_h(k) = ||r_k||_h / max(1, ||r_0||_h), starting at k=0.
The shared BE step uses ADMM from u0 with multiplier f(B_h u0) and
R_h ≤ 10⁻¹⁰. Startup is excluded from the measurements.
The first BDF2 solve starts from u1 with R_h ≤ 10⁻⁸. ADMM resets the
multiplier to zero, SecADMM uses the two-field prediction, and PSD
uses its native positive line search.

The native 3D MBE residual array equals the optimality residual times
mobility times the time step size. Divide out this factor before computing
the normalization. The startup process stores the initial BDF2 residual
norm in `initial_norm.txt`. Each timed solve checks it again at k=0.
The native solver receives the equivalent stopping threshold
(mobility × time step size) × tolerance × max(1, ||r_0||_h), with
its separate right-hand-side scaling disabled. The auxiliary ADMM tolerances are set to a
nonbinding finite value for this experiment. All three solvers evaluate
the common residual and energy every iteration, including k=0. The
driver checks the first crossing of the normalized tolerance and the
energy certificate. A separate NumPy calculation reconstructs
the residual from the first measured output using centered, periodic
finite differences and the six-component lift. Fields are float64
arrays of shape (N,N,N), with z contiguous. The summaries give both
the physical-array norm (`max_residual`) and the normalized residual
(`max_R_h`) over the three timed runs. The independent NumPy values
for the first measured output use the same normalization.

The experiment uses one warmup per solver, followed by three cyclically
ordered runs in fresh processes. The native C++ timer covers assembly,
updates and checks, excluding input, output and solver construction.
Memory is the process peak resident set size, including preallocated
workspaces. Each ADMM or SecADMM iteration costs two FFTs plus one
initial FFT per solve. PSD uses two FFTs per iteration. The common
residual here uses a finite-difference stencil, unlike the Fourier
evaluation in the PFC study. Compare times only within a given model,
grid and protocol. The last column of summary.csv is the median time
in ns divided by K M log2(M), where M=N^3.
