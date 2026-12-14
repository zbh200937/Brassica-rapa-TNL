#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

out=output/03_selection/orientation
mkdir -p "$out"
for aln in data/03_selection/alignments/I0065*_complete.fa; do
  iqtree3 -s "$aln" -m GTR+G4 -B 1000 -T "${THREADS:-2}" -pre "$out/$(basename "$aln" _complete.fa)"
done
