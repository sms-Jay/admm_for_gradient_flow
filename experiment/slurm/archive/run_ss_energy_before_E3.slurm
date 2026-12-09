#!/bin/bash
#SBATCH --job-name=ss_energy
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=ss_energy-%j.log

set -euo pipefail

# Submit from the project root, or set MBE_PROJECT_DIR to its absolute path.
# If necessary, load the same compiler/runtime module used to build the program.
# Example: module load gcc/<your-version>
# CLI: sbatch -p QUEUE run.slurm EXE [STOP_AFTER [RESUME]]
# In a GUI with no arguments, set the defaults below or export MBE_* variables.
project_dir=${MBE_PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}
exe=${1:-${MBE_EXE:-./build/mbe2d_experiments}}
stop_after=${2:-${MBE_STOP_AFTER:-1000}}
resume=${3:-${MBE_RESUME:-false}}
out_dir=results/ss_energy

if [[ -z ${SLURM_JOB_ID:-} ]]; then
    echo 'Submit with sbatch from the project root (do not run on the login node).' >&2
    exit 2
fi
if [[ ! $stop_after =~ ^[1-9][0-9]{0,5}$ ]] || (( stop_after > 500000 )); then
    echo 'STOP_AFTER must be a cumulative step from 1 to 500000.' >&2
    exit 2
fi
if [[ $resume != true && $resume != false ]]; then
    echo 'RESUME must be true or false.' >&2
    exit 2
fi

cd -- "$project_dir"
case "$exe" in
    /*) ;;
    *) exe="$PWD/$exe" ;;
esac
if [[ ! -f $exe || ! -x $exe ]]; then
    printf 'Executable not found or not executable: %s\n' "$exe" >&2
    echo 'Build the Linux experiment driver first, then pass its actual path.' >&2
    exit 2
fi
if [[ $resume == true && ! -s $out_dir/checkpoint.bin ]]; then
    printf 'No usable checkpoint found at %s/%s/checkpoint.bin\n' "$PWD" "$out_dir" >&2
    exit 2
fi
if [[ $resume == false && -e $out_dir/time_history.csv ]]; then
    printf 'Existing run detected at %s/%s; submit with RESUME=true to continue.\n' "$PWD" "$out_dir" >&2
    exit 2
fi

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
printf 'Program: %s\nOutput: %s/%s\nStop after: %s/500000; resume: %s; threads: %s\n' \
    "$exe" "$PWD" "$out_dir" "$stop_after" "$resume" "$OMP_NUM_THREADS"

exec srun "$exe" \
    --id ss_energy --mode evolution --model SS --method ADMM_J \
    --source none --initial literature_random --seed 20261119 \
    --mean 0 --amplitude 0.001 --lx 12.8 --ly 12.8 --nx 512 --ny 512 \
    --order 2 --epsilon 0.03 --mobility 1 --sigma 0.125 --rho 1 \
    --final_time 500 --steps 500000 --threads "$OMP_NUM_THREADS" \
    --tolerance 1e-9 --max_iterations 1000 --cold false --full_state false \
    --snapshots 1,10,50,100,500 --checkpoint_every 1000 \
    --output "$out_dir" --stop_after "$stop_after" --resume "$resume"
