#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python3 04_local_history/codon_distances.py
