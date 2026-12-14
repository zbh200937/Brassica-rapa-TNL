#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python3 03_selection/busted.py
python3 03_selection/domain_selection.py
python3 03_selection/soc3_diversity.py
python3 03_selection/orientation.py
python3 03_selection/surface_distances.py
python3 03_selection/residue_models.py
