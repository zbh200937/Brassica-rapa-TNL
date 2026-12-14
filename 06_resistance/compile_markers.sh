#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

mkdir -p output/bin
compiler=${CXX:-c++}
"$compiler" -std=c++17 -O2 06_resistance/markers/genome_counts.cpp -lz -o output/bin/genome_counts
"$compiler" -std=c++17 -O2 06_resistance/markers/read_counts.cpp -o output/bin/read_counts
