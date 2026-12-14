#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python3 02_phylogeny/receptor_domains.py
