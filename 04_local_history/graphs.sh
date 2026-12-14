#!/usr/bin/env bash
# Build one local graph from the extracted haplotypes of one syntenic interval.
set -euo pipefail
cd "$(dirname "$0")/.."
fasta=${1:?Provide a bgzip-compressed FASTA with a unique path per haplotype}
[[ -s "$fasta" ]] || { echo "Missing haplotype FASTA" >&2; exit 2; }
threads=${THREADS:-2}
prefix=$(basename "$fasta" .gz)
out="output/04_local_history/graphs/$prefix"
mkdir -p "$out"
n=$(gzip -dc "$fasta" | awk '/^>/{n++} END{print n+0}')
[[ $n -ge 2 ]] || { echo "At least two haplotypes are needed" >&2; exit 2; }
[[ -s "$fasta.fai" ]] || samtools faidx "$fasta"
pggb -i "$fasta" -o "$out" -n "$n" -t "$threads" -p 90 -s 2000
shopt -s nullglob
graphs=("$out"/*.smooth.final.og)
[[ ${#graphs[@]} -eq 1 ]] || { echo "Expected one smoothed graph" >&2; exit 1; }
odgi stats -i "${graphs[0]}" -S > "$out/stats.tsv"
odgi similarity -i "${graphs[0]}" -t "$threads" > "$out/similarity.tsv"
odgi depth -i "${graphs[0]}" -t "$threads" > "$out/depth.tsv"
