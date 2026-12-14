#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p output/figures
Rscript --vanilla 05_triplication/figure_5.R
Rscript --vanilla 05_triplication/supplement_12.R
Rscript --vanilla 05_triplication/supplement_13.R
python3 shared/figure_files.py Fig5 Supplementary_Fig12 Supplementary_Fig13
