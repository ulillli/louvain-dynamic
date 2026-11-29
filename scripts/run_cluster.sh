#!/bin/bash
#SBATCH --job-name=louvain
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --time=03:00:00
#SBATCH --output=louvain_%j.log

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close
export OMP_PLACES=cores

mkdir -p results

srun ./build/louvain_app --experiment \
    --graphs 1-27 \
    --threads 1,2,4,6,8,12 \
    --runs 3 \
    --data ./data \
    --output "results/run_${SLURM_JOB_ID}.csv"
