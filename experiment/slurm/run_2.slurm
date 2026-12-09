#!/bin/bash
#SBATCH --job-name=mbe_e4
#SBATCH --partition=amd_512
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
#SBATCH --output=mbe-e4-%j.log

set -euo pipefail

if [[ -z ${SLURM_JOB_ID:-} ]]; then
    printf '%s\n' 'Usage: sbatch run_2.slurm [cumulative_stop_step|smoke]' >&2
    exit 2
fi

cd -- "${E4_PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
if [[ ! -d experiment/configs/mbe_coarsening && -d ../../experiment/configs/mbe_coarsening ]]; then
    cd ../..
fi

if (( $# > 1 )); then
    printf '%s\n' 'Give one cumulative stop step or smoke.' >&2
    exit 2
fi
case_id=3d_nss
stop_after=${1:-0}
if [[ $stop_after == smoke ]]; then
    case_id=3d_nss_smoke
    stop_after=0
fi
if [[ ! $stop_after =~ ^(0|[1-9][0-9]{0,8})$ ]]; then
    printf '%s\n' 'The stop step must be a nonnegative integer. Use 0 for the full trajectory.' >&2
    exit 2
fi

threads=${SLURM_CPUS_PER_TASK:-16}
exe=./build/mbe3d_order2
if [[ ! -x $exe && -x ./experiment/build/mbe-e4-linux/mbe3d_order2 ]]; then
    exe=./experiment/build/mbe-e4-linux/mbe3d_order2
fi
config="experiment/configs/mbe_coarsening/$case_id.cfg"
output="experiment/results/E4/$case_id"
if [[ ! -x $exe || ! -r $config ]]; then
    printf '%s\n' 'Use the unpacked E4 package, or build with bash experiment/slurm/build_e4.sh from the repository.' >&2
    exit 2
fi

mkdir -p -- "$output"
exec 9>>"$output/.runner.lock"
if ! flock -n 9; then
    printf 'Another job is writing %s.\n' "$output" >&2
    exit 75
fi

report="$output/results.txt"
if [[ -f $report ]] && grep -Eq '^status=complete[[:space:]]*$' "$report"; then
    printf '%s is already complete.\n' "$case_id"
    exit 0
fi
resume=false
if [[ -s $output/checkpoint.bin ]]; then
    resume=true
elif [[ -e $output/diagnostics.csv || -e $output/fields.bin || -e $report ]]; then
    printf 'Existing output has no usable checkpoint: %s\n' "$output" >&2
    exit 2
fi

export OMP_NUM_THREADS="$threads"
export OMP_DYNAMIC=FALSE
printf 'Case: %s\nOutput: %s\nThreads: %s\nStop after: %s (0 = full run)\nResume: %s\n' \
    "$case_id" "$output" "$threads" "$stop_after" "$resume"

srun --ntasks=1 --cpus-per-task="$threads" --cpu-bind=cores "$exe" \
    --config "$config" --num_threads "$threads" --output "$output" \
    --stop_after "$stop_after" --resume "$resume"
