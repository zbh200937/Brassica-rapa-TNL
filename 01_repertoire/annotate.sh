#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

# A four-column assembly manifest and the profile databases are external inputs.
python3 01_repertoire/annotation/scan.py --project "${TNL_EXTERNAL:-external}" \
  --all-annotated --threads "${THREADS:-2}" "$@"
