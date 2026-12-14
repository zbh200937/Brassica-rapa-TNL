#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p output/figures
Rscript --vanilla 04_local_history/figure_4.R
Rscript --vanilla 04_local_history/supplement_09.R
Rscript --vanilla 04_local_history/supplement_10.R
Rscript --vanilla 04_local_history/supplement_11.R
python3 shared/figure_files.py Fig4 Supplementary_Fig9 Supplementary_Fig10 Supplementary_Fig11
