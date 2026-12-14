#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

# With REALIGN=1 rebuild the alignments. By default retain the published columns.
inputs=data/02_phylogeny/alignments
out=output/02_phylogeny/trees
mkdir -p "$out"
for domain in NB TIR; do
  aln="$inputs/backbone_${domain}_iqtree.aln.faa"
  if [[ ${REALIGN:-0} = 1 ]]; then
    aln="$out/$domain.faa"
    mafft --auto --thread "${THREADS:-2}" --quiet "$inputs/backbone_${domain}.faa" > "$aln"
  fi
  flags=()
  if [[ "$domain" = NB ]]; then
    flags=(-o Ref_AtNRG1.1,Ref_AtNRG1.2,Ref_ADR1)
  fi
  iqtree2 -s "$aln" -pre "$out/$domain" -m MFP -mset LG,JTT,WAG \
    -bb 1000 -alrt 1000 -nt "${THREADS:-2}" "${flags[@]}"
done
