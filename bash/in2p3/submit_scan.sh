#!/bin/bash
# Run a scan (configs/scan.yaml) on CC-IN2P3 htc, one node per shard.
#
# Usage:
#   ./submit_scan.sh SCAN_NAME N_SHARDS [pilot]
#
# A shard is one part of the scan, run by one node. With "pilot", only the
# first shard runs, to check that all works and get the time per nucleus.
#
# When the shards have stopped, a last job (run_pack.sh) packs the nuclei
# and scores the points. Wait for its end before submitting the same scan
# again: two of them at once could damage the files.
#
# Nuclei already done are kept: to resume, submit the same command again.
# Step by step: docs/commands.md, "On the cluster".

set -euo pipefail

SCAN_NAME=${1:?usage: $0 SCAN_NAME N_SHARDS [pilot]}
N_SHARDS=${2:?usage: $0 SCAN_NAME N_SHARDS [pilot]}
case "${3:-}" in
    "")    SHARDS=0-$((N_SHARDS - 1)) ;;
    pilot) SHARDS=0 ;;
    *)     echo "unknown option: $3 (only: pilot)" >&2; exit 1 ;;
esac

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
echo "  shards ${SHARDS}, scan cut in ${N_SHARDS}"

ARRAY_ID=$(sbatch --parsable \
                  --array="${SHARDS}" \
                  --export=ALL \
                  "${SCRIPT_DIR}/run_scan_shard.sh")
echo "  shards: job ${ARRAY_ID}"

# afterany: also when a shard failed or ran out of time
sbatch --dependency="afterany:${ARRAY_ID}" \
       --export=ALL \
       "${SCRIPT_DIR}/run_pack.sh"
