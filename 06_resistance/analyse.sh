#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python3 06_resistance/resistance.py
python3 06_resistance/marker_specificity.py
