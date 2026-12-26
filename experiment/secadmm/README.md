# SecADMM for convex splitting schemes

For the submission archive, start with `INDEX.txt` at the root of
`SecADMM_code.zip`. It maps each paper table and figure to the recorded
data and commands. Run the data checks in a fresh extraction. The Git
checkout omits these measurements. The optional runs below create new
records and are separate from the archived comparisons.

## Four numerical experiments

All production comparisons stop at the first iteration with
`R_h(k) = ||r_h(k)||_h / max(1, ||r_h(0)||_h) <= 1e-8`.
The numerator is the projected gradient of the time-step objective.
Cell volumes weight the norm. The denominator stays fixed within
a solve. The time-evolution equation residual is a separate diagnostic.
The common BE fields for the first BDF2 mesh and 3D timing
comparisons use 1e-10.
The supplementary tolerance studies deliberately vary the normalized
threshold. A diagnostic continuation never supplies an accepted field.

| Study | What to compare | Records under `experiment/results/` |
|---|---|---|
| Mesh and time step refinement | First BDF2 residual histories, empirical factors, maximum iterations with and without startup, zero iterations | `normalized/mesh`, `normalized/E13` |
| Efficiency | Six 100-step runs per solver in 2D, nine fixed BDF2 problems per solver in 3D | `experiment/secadmm/data/timed.zip` (from the repository root), `normalized/E16` |
| Two growing BCC crystals | Four views of the density and a separate statistical figure up to time 500 | `E19/normalized` |
| Coarsening of an SS film | Six height fields and statistics on a 512 × 512 grid up to time 1,000 | `E20/SS_N512_S100000_normalized`, `E20/analysis_N512` |

The 2D timing runs and the long simulations evaluate the quadratic
part with the maintained Fourier coefficients and the nonlinearity
on the grid. Three-dimensional fixed problems use a common check on the
physical arrays. Every comparison uses the same representation for
all solvers within a row. Timings are comparable only within the same
problem and measurement protocol.

## Individual studies

* [First BDF2 step](mesh/README.md), [joint refinement, 2D trajectories and the SS film](evolution/README.md).
* [Fixed histories](frozen/README.md), [Secant and prediction controls](secant_study/README.md).
* [Fixed-problem tolerances](tolerance/README.md), [finite stopping on independent histories](stopping/README.md).
* [3D PFC](three_d/README.md), [3D MBE](three_d/mbe/README.md).

## Rebuild from the supplied data

Run from the extracted code archive root. Raw measurements are
distributed separately from Git. The following commands require
Python 3.10 or later with NumPy. Do not use Python's `-O` option.
Verify checksums before regenerating outputs. The checks and table
builders do not run any PDE solver.

~~~powershell
python -B verify_archive.py
python -B experiment/secadmm/evolution/check_ss_long.py --normalized
python -B experiment/secadmm/three_d/check_growth.py --normalized
python -B experiment/secadmm/evolution/summarize.py --normalized
python -B experiment/secadmm/evolution/pair.py --normalized --check
python -B experiment/secadmm/stopping/audit.py
python -B experiment/secadmm/tolerance/analyze.py
python -B experiment/secadmm/secant_study/summarize.py
python -B experiment/secadmm/three_d/run.py check-frozen
python -B experiment/secadmm/three_d/mbe/run.py --check
python -B experiment/secadmm/three_d/run.py combine
python -B experiment/secadmm/paper_tables.py
python -B experiment/secadmm/reproduce.py build/rebuilt
python -B experiment/secadmm/comparisons.py --out build/rebuilt
~~~

Choose a fresh `build/rebuilt` directory. The two final commands
produce the main tables, the timing summaries, and
the replay comparisons. The other commands rebuild tables and
CSV inputs inside the corresponding study's analysis directory.
The manuscript and supplement contain the tables directly. The
generated table fragments serve only to check or update the entries.

## MATLAB vector graphics

From the same root in MATLAB R2026b, after the data checks:

~~~matlab
addpath('experiment/matlab','experiment/secadmm/three_d', ...
        'experiment/secadmm/evolution','experiment/secadmm/secant_study')
plot_mesh_and_film('build/rebuilt','pair')
plot_secadmm('build/rebuilt','build/rebuilt')
plot_tolerances
plot_stopping
plot_secant
plot_evolution_studies
plot_mesh_and_film('build/rebuilt','film')
plot_e19('normalized')
plot_ss_long('normalized')
~~~

The first two commands with `build/rebuilt` write the paired mesh,
replay and independent trajectory figures there. The film command
also computes the spectral length in `ss_frames.csv`. Other PDFs
are written next to their respective analysis files or, for the
crystal, in `E19/normalized/bcc`. Check the mass change against the
sampled initial field. A logged mean equal to its initial value at
output precision can coexist with nonzero drift in the saved arrays.

## Optional new measurements

Use a fresh working copy for new measurements. Move the archived
`experiment/results` outside that copy before using the default
output paths. The drivers refuse to replace existing trajectories.
In a repository checkout the earlier experiments are separate from
this study. The build requires CMake 3.16 or later, C++17 and OpenMP.
On Linux omit the MinGW generator and the executable suffix.

~~~powershell
cmake -S experiment -B experiment/build/extension -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build experiment/build/extension --parallel 4
ctest --test-dir experiment/build/extension --output-on-failure
python -B experiment/secadmm/mesh/mesh.py experiment/build/smoke --exe experiment/build/extension/phase_experiment.exe --smoke --fresh-be
~~~

Follow the individual study instructions for fresh runs. Generate the
joint-refinement measurements before the stopping study, and the
fixed histories in the tolerance study before the secant controls.
For a new batch of 2D performance measurements use

~~~powershell
python -B experiment/secadmm/run.py timed experiment/build/extension/phase_experiment.exe experiment/build/measurements/timed
~~~

This schedules a warm-up and five measured repetitions per solver
and problem. After the mesh and frozen studies, run the following in that copy.

~~~powershell
python -B experiment/secadmm/reproduce.py build/fresh --raw experiment/build/measurements
python -B experiment/secadmm/comparisons.py --out build/fresh --data build/fresh/data
~~~

Keep the archive's timed.zip
separate from new measurements. Each history advances independently.
The procedure uses equal normalized tolerances. The corresponding
absolute thresholds can differ.

