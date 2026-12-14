#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

# Pass a local assembly, compressed or plain FASTA. Write one row per marker.
assembly=${1:?Expected an assembly FASTA file}
[[ -s "$assembly" ]] || { echo "Missing assembly" >&2; exit 2; }
[[ -x output/bin/genome_counts ]] || bash 06_resistance/compile_markers.sh
mkdir -p output/06_resistance/assembly_counts
output/bin/genome_counts data/06_resistance/panel/v2_panel_plus_ctrl_31mers.txt \
  "$assembly" "output/06_resistance/assembly_counts/$(basename "$assembly").tsv"
