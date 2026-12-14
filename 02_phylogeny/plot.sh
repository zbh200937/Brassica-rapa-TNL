#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p output/figures
Rscript --vanilla 02_phylogeny/figure_2.R
Rscript --vanilla 02_phylogeny/supplement_05.R
python3 shared/figure_files.py Fig2 Supplementary_Fig5
