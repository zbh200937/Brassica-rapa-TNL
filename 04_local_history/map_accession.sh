#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

# Supply an interleaved, paired FASTQ file for one listed accession.
taxon=${1:?Supply an accession from accessions.tsv}
external=${TNL_EXTERNAL:-external}
srr=$(awk -F '\t' -v key="$taxon" '$1==key { print $2 }' data/04_local_history/accessions.tsv)
[[ -n "$srr" && "$taxon" != */* ]] || { echo "Unknown accession" >&2; exit 2; }
regions=data/04_local_history/regions/01d_v2_streaming_extract.bed
reads="$external/reads/$srr.fastq.gz"
[[ -s "$reads" && -s "$external/DH40.fasta" ]] || { echo "Reference or paired reads missing" >&2; exit 2; }
[[ -x output/bin/read_counts ]] || bash 06_resistance/compile_markers.sh
root=output/population
mkdir -p "$root"/{bams,callable_beds,kmer_json,counts}
id="${taxon}__${srr}"
bam="$root/bams/$id.bam"
counts="$root/counts/$id.tsv"
bed="$root/callable_beds/$id.callable_dp3.bed.gz"
gzip -dc "$reads" | output/bin/read_counts data/06_resistance/panel/v2_panel_plus_ctrl_31mers.txt "$counts"
gzip -dc "$reads" |
  minimap2 -ax sr --secondary=no -t "${THREADS:-2}" -K 100M -R "@RG\\tID:$taxon\\tSM:$taxon" "$external/DH40.fasta" - |
  samtools view -bh -F 2308 -f 2 -q 30 -L "$regions" - |
  samtools sort -@ 2 -m 1536M -o "$bam" -
samtools index "$bam"
samtools depth -b "$regions" -Q 30 -q 20 "$bam" |
  awk 'BEGIN{OFS="\t"} $3>=3 {if($1!=chr || $2!=end+1){if(chr!="") print chr,start,end; chr=$1;start=$2-1} end=$2} END{if(chr!="") print chr,start,end}' |
  gzip -c > "$bed"
bp=$(gzip -dc "$bed" | awk '{n+=$3-$2} END{print n+0}')
python3 04_local_history/population/count_summary.py "$taxon" "$counts" "$bp"
