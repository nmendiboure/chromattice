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
# in one file, point_0012.tar: a few big files copy much faster than many
# small ones. If a shard fails or runs out of time, submit the same
# command again: the nuclei already done (in the folders or the tars) are
# kept. Raising `points` or `nuclei` in the yaml and submitting again adds
# the missing ones, to the same folder.
#
# Examples:
#   ./submit_scan.sh scan1 64 0      # pilot: 1/64 of the scan on one node
#                                    # (~20 min), gives the time per nucleus
#   ./submit_scan.sh scan1 6         # then the whole scan on 6 nodes: the
#                                    # pilot nuclei are kept
#
# Then copy the folder back (rsync -av) and:
#   chromattice score -i $OUTDIR -e real_map.mcool
# To look at one point: tar xf point_0012.tar gives point_0012/, the same
# files as `chromattice batch`.

set -euo pipefail

SCAN_NAME=${1:?usage: $0 SCAN_NAME N_SHARDS [WHICH]}
N_SHARDS=${2:?usage: $0 SCAN_NAME N_SHARDS [WHICH]}
WHICH=${3:-0-$((N_SHARDS - 1))}

SCAN_YAML=/sps/lbmc/nmendibo/chromattice-src/configs/scan.yaml
OUTDIR=/sps/lbmc/nmendibo/chromattice-data/scans/${SCAN_NAME}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$OUTDIR"
cd "$OUTDIR"  # the logs go there

export SCAN_YAML OUTDIR N_SHARDS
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
