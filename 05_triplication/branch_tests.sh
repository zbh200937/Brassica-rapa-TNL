#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

out=output/05_triplication/branches
for group in controls receptors; do
  mkdir -p "$out/$group"
  for tree in data/05_triplication/hyphy/"$group"/*.relax.nwk; do
    prefix=${tree%.relax.nwk}
    hyphy CPU="${THREADS:-2}" relax --alignment "$prefix.codon.fa" --tree "$tree" \
      --test Test --reference Reference --srv Yes --models Minimal \
      --output "$out/$group/$(basename "$prefix").json"
  done
done
