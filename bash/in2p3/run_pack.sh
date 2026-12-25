#!/bin/bash
#SBATCH --job-name=chromattice_pack
#SBATCH --output=pack_%j.log
#SBATCH --error=pack_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --hint=nomultithread
#SBATCH --mem=48G              # up to 2 GB per point being scored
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

# Compare each point with the real map, for several contact distances (1, 2,
# 3 and 4 layers of neighbours) -> score_1.2/, score_1.55/...
# One distance after the other: each one already uses all the cores
for d in 1.2 1.55 1.85 2.1; do
    chromattice score -i "$OUTDIR" -o "$OUTDIR/score_$d" -d "$d" \
        -e "$CHROMATTICE_SRC/resources/hicmap/AD265_AD266_S288c_1kb.mcool" \
        --viewpoint V:116167 \
        -w "$SLURM_CPUS_PER_TASK"
    echo "[$(date)] scored with -d $d"
done
