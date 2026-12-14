#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python3 01_repertoire/repertoire.py
python3 01_repertoire/expression.py
