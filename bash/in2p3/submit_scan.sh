#!/bin/bash
# Run a scan (configs/scan.yaml) on CC-IN2P3 htc, one node per shard.
#
# Usage:
#   ./submit_scan.sh SCAN_NAME N_SHARDS [WHICH]
#
# WHICH: the shards to run, as Slurm writes it (default: all of them,
# 0-(N_SHARDS-1)). "0" runs shard 0 only, "0-3%2" shards 0 to 3, 2 at once.
#
# Shard 0 does the first nuclei of every point, shard 1 the next ones...
# When all the shards have stopped, a last job puts the nuclei of each point
# in one file, point_0012.tar (faster to copy than many small ones), then
# scores the points, in score/. If a shard fails or runs out of time, submit
# the same command again: the nuclei already done (in the folders or the
# tars) are kept. Raising `points` or `nuclei` in the yaml and submitting again adds
# the missing ones, to the same folder.
#
# Examples:
#   ./submit_scan.sh scan2 100 0     # pilot: 1/100 of the scan on one node
#                                    # (~20 min), gives the time per nucleus.
#                                    # Too few nuclei to score: the last job
#                                    # says so, and that is normal
#   ./submit_scan.sh scan2 10        # then the whole scan on 10 nodes
#                                    # (~2.5 h): the pilot nuclei are kept
#
# Then copy the scores back: rsync -av .../scan2/score . (a few files)
# See docs/commands.md and docs/scoring.md.

set -euo pipefail

SCAN_NAME=${1:?usage: $0 SCAN_NAME N_SHARDS [WHICH]}
N_SHARDS=${2:?usage: $0 SCAN_NAME N_SHARDS [WHICH]}
WHICH=${3:-0-$((N_SHARDS - 1))}

CHROMATTICE_SRC=/sps/lbmc/nmendibo/chromattice-src
SCAN_YAML=${CHROMATTICE_SRC}/configs/scan.yaml
OUTDIR=/sps/lbmc/nmendibo/chromattice-data/scans/${SCAN_NAME}

if [ ! -x "$CHROMATTICE_SRC/.venv/bin/chromattice" ]; then
    echo "no .venv in $CHROMATTICE_SRC: run uv sync there" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$OUTDIR"
cd "$OUTDIR"  # the logs go there

export CHROMATTICE_SRC SCAN_YAML OUTDIR N_SHARDS
echo "scan ${SCAN_YAML}"
echo "  -> ${OUTDIR}"
echo "  shards ${WHICH} of 0-$((N_SHARDS - 1))"

ARRAY_ID=$(sbatch --parsable \
                  --array="${WHICH}" \
                  --export=ALL \
                  "${SCRIPT_DIR}/run_scan_shard.sh")
echo "  shards: job ${ARRAY_ID}"

# afterany: also when a shard failed or ran out of time
sbatch --dependency="afterany:${ARRAY_ID}" \
       --export=ALL \
       "${SCRIPT_DIR}/run_pack.sh"
