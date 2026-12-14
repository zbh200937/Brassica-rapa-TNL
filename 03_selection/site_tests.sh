#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

# Optional positional argument is an alignment key, without .codon.fa.
out=output/03_selection/sites
mkdir -p "$out"
for aln in data/03_selection/codons/*.codon.fa; do
  name=$(basename "$aln" .codon.fa)
  [[ -z "${1:-}" || "$name" = "$1" ]] || continue
  tree="${aln%.codon.fa}.nwk"
  if [[ "${REBUILD_TREES:-0}" = 1 ]]; then
    tree="$out/$name.nwk"
    "${FASTTREE:-FastTree}" -nt -gtr -quiet "$aln" > "$tree"
  fi
  for model in fubar meme; do
    hyphy CPU=1 "$model" --alignment "$aln" --tree "$tree" --output "$out/$name.$model.json"
  done
  seen=yes
done
[[ "${seen:-}" = yes ]] || { echo "No matching alignment" >&2; exit 2; }
