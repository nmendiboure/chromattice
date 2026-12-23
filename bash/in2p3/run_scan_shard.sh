#!/bin/bash
#SBATCH --job-name=chromattice_scan
#SBATCH --output=scan_%A_%a.log
#SBATCH --error=scan_%A_%a.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --hint=nomultithread   # one nucleus per physical core
#SBATCH --mem=32G              # ~0.3 GB per nucleus running
#SBATCH --time=10:00:00
#SBATCH --partition=htc
# --array is set by submit_scan.sh: one shard (one node) per array task

set -euo pipefail

: "${SCAN_YAML:?set by submit_scan.sh}"
: "${CHROMATTICE_SRC:?set by submit_scan.sh}"
: "${OUTDIR:?set by submit_scan.sh}"
: "${N_SHARDS:?set by submit_scan.sh}"
: "${SLURM_ARRAY_TASK_ID:?must run as a Slurm job array}"

# Numba and NumPy must not start threads: one core per nucleus
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

# Made by `uv sync` on the login node: a job downloads nothing
source "$CHROMATTICE_SRC/.venv/bin/activate"

echo "[$(date)] shard ${SLURM_ARRAY_TASK_ID}/$((N_SHARDS - 1)) on $(hostname)," \
     "${SLURM_CPUS_PER_TASK} cores"

# One .h5 per nucleus, as `chromattice batch` writes them:
# OUTDIR/point_0012/nucleus_0003.h5
chromattice scan -c "$SCAN_YAML" \
    -o "$OUTDIR" \
    --shard "$SLURM_ARRAY_TASK_ID" \
    --shards "$N_SHARDS" \
    -w "$SLURM_CPUS_PER_TASK"

echo "[$(date)] shard ${SLURM_ARRAY_TASK_ID} done"
