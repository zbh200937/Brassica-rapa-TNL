#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

# Requires the per-accession files from map_accession.sh and the population tools.
case "${1:?Choose joint, genealogies or demography}" in
  joint) python3 04_local_history/population/joint_genotypes.py --cohort-tag clean368 --workers "${THREADS:-2}" ;;
  genealogies) python3 04_local_history/population/local_genealogies.py --cohort-tag clean368 --workers "${THREADS:-2}" ;;
  demography) python3 04_local_history/population/demography.py ;;
  *) echo "Expected joint, genealogies or demography" >&2; exit 2 ;;
esac
