#!/bin/bash
#SBATCH --job-name=louvain
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=03:00:00
#SBATCH --exclusive
#SBATCH --output=louvain_%j.log

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"

APP=${APP:-build/louvain_app}
RUNS=${RUNS:-3}
GRAPHS=${GRAPHS:-1-27}
MAX_THREADS=${SLURM_CPUS_PER_TASK:-$(nproc)}
if [ -z "${THREADS:-}" ]; then
    # 1, 2, 4, 8, ... и само максимальное число
    THREADS=1
    t=2
    while [ "$t" -lt "$MAX_THREADS" ]; do
        THREADS="$THREADS,$t"
        t=$((t * 2))
    done
    if [ "$MAX_THREADS" -gt 1 ]; then
        THREADS="$THREADS,$MAX_THREADS"
    fi
fi

# потоки не переезжают между ядрами во время замера
export OMP_PROC_BIND=${OMP_PROC_BIND:-close}
export OMP_PLACES=${OMP_PLACES:-cores}

if [ ! -x "$APP" ]; then
    echo "no executable $APP: build first (cmake -S . -B build && cmake --build build -j)" >&2
    exit 1
fi

mkdir -p results/cluster
OUT=results/cluster/run_${SLURM_JOB_ID:-$(date +%Y%m%d_%H%M%S)}.csv
echo "app=$APP runs=$RUNS threads=$THREADS graphs=$GRAPHS -> $OUT"
"$APP" --experiment --runs "$RUNS" --threads "$THREADS" --graphs "$GRAPHS" --output "$OUT"
echo "done: $OUT"
