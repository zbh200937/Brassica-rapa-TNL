#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p output/figures
Rscript --vanilla 03_selection/figure_3.R
Rscript --vanilla 03_selection/supplement_06.R
Rscript --vanilla 03_selection/supplement_07.R
Rscript --vanilla 03_selection/supplement_08.R
python3 shared/figure_files.py Fig3 Supplementary_Fig6 Supplementary_Fig7 Supplementary_Fig8
