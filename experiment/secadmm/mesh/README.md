# First BDF2 step under grid refinement

Use the shared periodic solver and the smooth cases in ../cases.json.
Run from the repository root. Windows commands below assume a Release
build of phase_experiment. On Linux, pass the path without .exe.

    python -B experiment/secadmm/mesh/mesh.py experiment/results/normalized/mesh --exe experiment/build/extension/phase_experiment.exe --threads 4

For each of SS, NSS with beta = 1 and 2, and PFC on N = 32, 64, 128,
256 and 512, ADMM generates one common BE field at R_h <= 1e-10.
The two measured solves use ADMM and SecADMM on the next BDF2 problem
with R_h <= 1e-8 and a limit of 160 iterations. Here R_h is the norm
of the projected gradient divided by the larger of one and the
initial norm on that problem. The quadratic term uses the maintained
Fourier coefficients. The nonlinear term uses the grid values.
The common BE step is excluded from the counts. If the original E11
BE records are present, the script checks their solver settings and
field hashes before copying these inputs. If unavailable, or when
--fresh-be is set, the driver computes one startup per model and grid.

There is one solve per method and problem. This study does not compare
timings. Raw logs, arrays and arguments are kept in raw/. The script
checks the BE history and accepted field hashes, first normalized
threshold crossing, acceptance, and reported count. It archives the
original CSV values in runs.csv.gz, be.csv.gz and bdf2.csv.gz under
the new output directory. Use a new directory for each computation.

## Tables and figure without a solve

    python -B experiment/secadmm/mesh/mesh.py experiment/results/normalized/mesh --joint experiment/results/normalized/E13/analysis/statistics.csv

The default archive is experiment/results/normalized/mesh. To read a
different normalized archive, pass --archive DIR. The optional --joint
table reports the range of maximum counts over grids including and
excluding BE startup, based on the independent E13 measurements.

In MATLAB, run

    addpath('experiment/matlab')
    plot_mesh_and_film([],'pair')

The file experiment/results/normalized/figures/mesh_pair.pdf and the
table mesh_pair.tex use the same histories. We fit log(R_h) on iteration
indices 1 through K-1, where K is the first crossing. A fit requires at
least two points. For exactly two points the factor is their ratio.
The fitted indices and factors are saved in mesh_pair.csv. These are
empirical factors over the selected interval.

## Earlier archive

The three gzip files next to mesh.py, where available, contain the
earlier absolute grid-residual comparison. To audit those records
separately, use a distinct output path and --legacy-absolute.
No previous count or residual is used to construct a normalized run.
