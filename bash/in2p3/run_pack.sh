#!/bin/bash
#SBATCH --job-name=chromattice_pack
#SBATCH --output=pack_%j.log
#SBATCH --error=pack_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --hint=nomultithread
#SBATCH --mem=32G              # ~1 GB per point being scored
#SBATCH --time=02:00:00
#SBATCH --partition=htc
# Started by submit_scan.sh once all the shards have stopped

set -euo pipefail

: "${CHROMATTICE_SRC:?set by submit_scan.sh}"
: "${OUTDIR:?set by submit_scan.sh}"

# NumPy must not start threads: one core per point
export OMP_NUM_THREADS=1

# Made by `uv sync` on the login node: a job downloads nothing
source "$CHROMATTICE_SRC/.venv/bin/activate"

# point_0012/nucleus_*.h5 -> point_0012.tar (not compressed)
chromattice pack -i "$OUTDIR"

echo "[$(date)] packed"

# Compare each point with the real map -> score/
chromattice score -i "$OUTDIR" \
    -e "$CHROMATTICE_SRC/resources/hicmap/AD265_AD266_S288c_1kb.mcool" \
    --viewpoint V:116167 \
    -w "$SLURM_CPUS_PER_TASK"

echo "[$(date)] scored"
