# Normalized stopping along accepted trajectories

The two supplementary tolerance studies use one set of 100-step runs.
The 72 base trajectories cover SS, NSS with beta = 1 and 2, and PFC,
each on N = 64, 128 and 256 with tolerances 1e-3 through 1e-8.
Eighteen additional PFC cases use time step sizes 1/16 and 1/32,
N = 64, 128 and 256 and tolerances 1e-4, 1e-6 and 1e-8. These also
take exactly 100 steps, so their final times are 6.25 and 3.125.

## Reproduction

Use Python 3.10 or newer with NumPy. Run from the repository root.
The commands assume that the normalized E13 batch and its analysis
are complete. Use the same executable and thread count as E13.

    python -B experiment/secadmm/stopping/advance.py --plan
    python -B experiment/secadmm/stopping/advance.py --exe experiment/build/extension/phase_experiment.exe --threads 2 --jobs 4 --resume
    python -B experiment/secadmm/stopping/audit.py

Use the executable without .exe on Linux. The first command only lists
the inputs. The second checks the executable digest and the complete
configuration of the 12 overlapping 1e-8 cases and reads them directly
from experiment/results/normalized/E13. It runs the remaining 78
trajectories and stores logs and fields in experiment/results/normalized/stopping.
Use --resume to skip successfully completed matching cases.
Use --results DIR on both scripts to select another results root, with
E13 and stopping below it. Use --independent for a fresh run of all 90
trajectories without sharing the 12 measurements. The audit requires
the E13 summary for the joint-refinement panel. Supply --joint FILE
to select another normalized E13 summary.

After the audit, run in MATLAB from the same project root

    addpath('experiment/matlab')
    plot_stopping

The audit and plotting functions read saved records only. Outputs are in
experiment/results/normalized/stopping/analysis.

## Parameters and audit

All runs use the smooth data from ../cases.json. The original time
step sizes are 0.01 for SS, 0.004 for NSS and 1/8 for PFC. One BE
step with zero initial multiplier precedes 99 stabilized BDF2 steps.
Each trajectory advances from its own accepted fields. The first
residual check occurs before prediction. For a nonzero iteration count
the prediction uses two fields at step 2 and three fields thereafter.

The maintained Fourier coefficients supply the quadratic term in the
projected gradient. The nonlinear term uses grid values. For each
solve, R_h divides its discrete L2 norm by the larger of one and its
initial norm. At each level the audit checks the first crossing of
R_h <= 10^(-p), the iteration limit, the residual work and energy
balance, and the mass drift. The fresh grid transform is diagnostic.
The divisor is recovered from the recorded positive absolute and
normalized residual at acceptance when the initial normalized value
is one. If that pair vanishes, the terminal grid diagnostic supplies
a second pair with the same divisor. An initial normalized value of
one alone cannot determine the divisor.

- levels.csv and statistics.csv cover all trajectories. Absolute mass
  drift is absolute mean drift multiplied by the area. The signed
  energy balance uses the physical energy change on BE and the
  modified energy change thereafter.
- history0.tex, history1.tex and histories.pdf use 54 trajectories
  at p = 4, 6, 8. K includes startup, Z counts zero iterations, A is
  the largest unscaled norm in the maintained representation and D
  is the largest divisor. The last column reports the largest R_h.
- stopping.tex, stopping_details.tex and stopping.pdf use the 24
  base trajectories at N = 64. Twelve also appear in the 54-case
  subset. The joint PFC panel reads the E13 summary independently.
  Conditional averages exclude levels accepted at iteration zero.

No timing comparison should be inferred from concurrent runs.
