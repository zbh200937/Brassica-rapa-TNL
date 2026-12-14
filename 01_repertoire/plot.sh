#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p output/figures
Rscript --vanilla 01_repertoire/figure_1.R
Rscript --vanilla 01_repertoire/supplement_02.R
Rscript --vanilla 01_repertoire/supplement_03.R
Rscript --vanilla 01_repertoire/supplement_04.R
python3 01_repertoire/supplement_01.py
python3 shared/figure_files.py Fig1 Supplementary_Fig1 Supplementary_Fig2 Supplementary_Fig3 Supplementary_Fig4
