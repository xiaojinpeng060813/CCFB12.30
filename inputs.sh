#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
root=$(cd "$(dirname "$0")" && pwd)
cache=$(realpath "$1")
work=$(mktemp -d)
echo "Private work directory: $work"
mkdir "$work/private"
ln -s "$cache" "$work/private/cache"
cd "$work/private"
python3 -c 'import sys;sys.exit(not __debug__)'
python3 "$root/code/source.py" > rebuild.log
cmp reconstructed/transforms.csv "$root/code/tables/transforms.csv"
cd ..
g++ -O3 -std=c++17 "$root/code/two_sides.cpp" -o sweep
mapfile -t ids < <(tail -n+2 "$root/code/tables/transforms.csv" | cut -d, -f1)
./sweep "${ids[@]}" > sweep.csv
cmp sweep.csv "$root/results/sweep.csv"
python3 "$root/code/observations.py" > counts.txt
cmp counts.txt "$root/results/counts.txt"
echo 'PASS: 19 matrices reconstructed, two sweeps and event counts checked.'
