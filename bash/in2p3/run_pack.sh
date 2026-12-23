#!/bin/bash
#SBATCH --job-name=chromattice_pack
#SBATCH --output=pack_%j.log
#SBATCH --error=pack_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --partition=htc
# Started by submit_scan.sh once all the shards have stopped

set -euo pipefail

: "${CHROMATTICE_SRC:?set by submit_scan.sh}"
: "${OUTDIR:?set by submit_scan.sh}"

# Made by `uv sync` on the login node: a job downloads nothing
source "$CHROMATTICE_SRC/.venv/bin/activate"

# point_0012/nucleus_*.h5 -> point_0012.tar (not compressed)
chromattice pack -i "$OUTDIR"

echo "[$(date)] packed"
