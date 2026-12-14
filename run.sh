#!/usr/bin/env bash
# Run from any working directory. Expensive upstream jobs are separate.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
action=${1:-all}
part=${2:-all}
case "$action" in
    verify) python3 shared/verify_files.py; exit ;;
    check) python3 shared/check_results.py; exit ;;
    all|analysis|plots|structures) ;;
    *) echo "Usage: bash run.sh [all|analysis|plots|structures|verify|check] [1..6]" >&2; exit 2 ;;
esac
case "$part" in
    all) sections=(0[1-6]_*) ;;
    [1-6]) sections=(0"$part"_*) ;;
    *) echo "Use an integer from 1 to 6" >&2; exit 2 ;;
esac
for section in "${sections[@]}"; do
    printf '%s\n' "$section"
    case "$action" in
        all|analysis) bash "$section/analyse.sh" ;;
    esac
    case "$action" in
        all|plots) bash "$section/plot.sh" ;;
        structures) if [[ -f "$section/structure.sh" ]]; then bash "$section/structure.sh"; fi ;;
    esac
done
if [[ "$part" = all && ( "$action" = analysis || "$action" = all ) ]]; then
    python3 shared/check_results.py
fi
