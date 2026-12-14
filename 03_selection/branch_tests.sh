#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

# Use the separate foreground labels for the two branch tests.
out=output/03_selection/branches
mkdir -p "$out"
for tree in data/03_selection/hyphy/clade_tests/*.bph.nwk; do
  prefix=${tree%.bph.nwk}
  key=$(basename "$prefix")
  hyphy CPU="${THREADS:-2}" busted-ph --alignment "$prefix.bph.codon.fa" \
    --tree "$tree" --branches Test --srv Yes --output "$out/$key.bph.json"
  for srv in Yes No; do
    hyphy CPU="${THREADS:-2}" relax --alignment "$prefix.relax.codon.fa" \
      --tree "$prefix.relax.nwk" --test Test --reference Reference --srv "$srv" \
      --models Minimal --output "$out/$key.relax.$srv.json"
  done
done
