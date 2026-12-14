#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p output/figures
Rscript --vanilla 06_resistance/figure_6.R
Rscript --vanilla 06_resistance/supplement_14.R
Rscript --vanilla 06_resistance/supplement_15.R
python3 shared/figure_files.py Fig6 Supplementary_Fig14 Supplementary_Fig15
