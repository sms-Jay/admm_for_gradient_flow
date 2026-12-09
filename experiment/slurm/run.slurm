#!/bin/bash
#SBATCH --job-name=mbe_e3
#SBATCH --array=0-1%2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=4G
#SBATCH --time=2-00:00:00
#SBATCH --output=mbe-e3-%A_%a.log

set -euo pipefail

# Build once from the repository root with a C++17/OpenMP toolchain.
# cmake -S experiment -B experiment/build/mbe-e3-linux -DCMAKE_BUILD_TYPE=Release
# cmake --build experiment/build/mbe-e3-linux --parallel 8
# sbatch experiment/slurm/run.slurm
# Optional: sbatch --time=02:00:00 experiment/slurm/run.slurm 1000
# Re-submit to resume. Keep the same --cpus-per-task when resuming.

if [[ -z ${SLURM_JOB_ID:-} ]]; then
    echo 'Submit this script with sbatch from the extracted directory.' >&2
    exit 2
fi
cd -- "${MBE_PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
if [[ ! -d experiment && -f ../../experiment/CMakeLists.txt ]]; then
    cd ../..
fi
case "${SLURM_ARRAY_TASK_ID:-}" in
    0)
        id=E3_SS_T1000
        case_args=(
            --benchmark https://arxiv.org/abs/1607.01475 --notes published_uniform_random_rule__project_seed_2026__sampled_mean_retained --model SS --epsilon 0.03
            --rho 1 --rho_reference 0 --rho_policy fixed_numerical_baseline
        )
        ;;
    1)
        id=E3_NSS_T1000
        case_args=(
            --benchmark https://arxiv.org/abs/1903.03296 --notes adapted_initial_state__PSD_uniform_rule__author_initial_field_unavailable --model NSS --epsilon 0.02
            --rho 1.4577379737113252 --rho_reference 1.4577379737113252 --rho_policy theory_sqrt_beta_minus_1_times_beta_plus_1over8
        )
        ;;
    *) echo 'Array index must be 0 (SS) or 1 (NSS).' >&2; exit 2 ;;
esac

threads=${SLURM_CPUS_PER_TASK:-16}
stop_after=${1:-0}
if [[ ! $threads =~ ^([1-9]|1[0-6])$ ]]; then
    echo 'Choose 1 to 16 CPUs per task for this solver.' >&2
    exit 2
fi
if [[ ! $stop_after =~ ^(0|[1-9][0-9]{0,5})$ ]] || (( stop_after > 100000 )); then
    echo 'The optional cumulative stop step must be between 0 and 100000.' >&2
    exit 2
fi

build=build
if [[ ! -x $build/phase_experiment && -x experiment/build/mbe-e3-linux/phase_experiment ]]; then
    build=experiment/build/mbe-e3-linux
fi
exe="$build/phase_experiment"
if [[ ! -x $exe || ! -s $build/source.sha256 ]]; then
    echo 'Build the Linux executable first (see the commands at the top of run.slurm).' >&2
    exit 2
fi
output="experiment/results/E3/runs/$id/repeat_1"
previous="results/runs/$id/repeat_1"
if [[ ! -d $output && -d $previous ]]; then
    output=$previous
fi
mkdir -p -- "$output"
exec 9>>"$output/.run.lock"
if ! flock -n 9; then
    echo "Another job already writes $output." >&2
    exit 75
fi

resume=false
report="$output/results.txt"
if [[ -f $report ]]; then
    source_hash=$(<"$build/source.sha256")
    source_hash=${source_hash%$'\r'}
    if ! grep -Eq "^source_sha256=$source_hash[[:space:]]*$" "$report"; then
        echo "Source fingerprint does not match $report." >&2
        exit 2
    fi
    if grep -Eq '^status=complete[[:space:]]*$' "$report"; then
        echo "$id is already complete."
        exit 0
    fi
fi
if [[ -s $output/checkpoint.bin ]]; then
    resume=true
    if (( stop_after > 0 )) && [[ -f $output/time_history.csv ]]; then
        last_step=$(awk -F, 'NR==1 {for(i=1;i<=NF;i++) if($i=="accepted") col=i; next}
            col && $col==1 {step=$1} END {print step+0}' "$output/time_history.csv")
        if (( last_step >= stop_after )); then
            printf '%s has logged step %s. Submit with a larger stop step or omit it to continue.\n' "$id" "$last_step"
            exit 0
        fi
    fi
elif [[ -e $output/time_history.csv || -e $report ]]; then
    echo "Existing output has no usable checkpoint: $output" >&2
    exit 2
fi

common_args=(
    --study E4 --role long --method ADMM_J --initial literature_random
    --source none --mode evolution --nx 512 --ny 512
    --lx 12.8 --ly 12.8 --order 2 --steps 100000
    --final_time 1000 --start_time 0 --restart true --mean 0
    --amplitude 0.05 --rho_ratio 1 --beta 2 --mobility 1
    --sigma 0.125 --tolerance 1E-08 --state_tolerance 1E-08 --seed 2026
    --radius 18 --max_iterations 20000 --checkpoint_every 100 --history_step 0
    --repeat 1 --rng_grid 512 --cold false --full_state false
    --capture false --snapshots 0,10,50,100,400,1000 --replay_times 100 --reference_scheme none
)
export OMP_NUM_THREADS="$threads"
export OMP_DYNAMIC=FALSE
printf 'Case: %s\nOutput: %s\nThreads: %s\nStop after: %s (0 = full run)\nResume: %s\n' \
    "$id" "$output" "$threads" "$stop_after" "$resume"

srun --ntasks=1 --cpus-per-task="$threads" --cpu-bind=cores "$exe" \
    "${common_args[@]}" "${case_args[@]}" --id "$id" --threads "$threads" \
    --output "$output" --stop_after "$stop_after" --resume "$resume"
