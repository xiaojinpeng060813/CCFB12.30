#!/usr/bin/env bash
# Run from the root. One authorized SuiteSparse download, unchanged.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
HERE="$PWD"
a=$(realpath "$1")
test "$(sha256sum "$a"|cut -d' ' -f1)" = 7b04248bad3f6609fe8606133d754725c9a37945320fb0bac72bf7df8d1da71f
python3 -c 'import sys; sys.exit(not __debug__)'
dir=$(mktemp -d)
mkdir -p "$dir/reviewer/inputs"
ln -s "$a" "$dir/reviewer/inputs/lp_fit1d.tar.gz"
for f in experiment theory; do ln -s "$HERE/$f" "$dir/$f";done
cp reviewer/*.py "$dir/reviewer/"
echo "Verifying fresh fit-Y from $(sha256sum "$a"| cut -d' ' -f1)"
for f in fitproof forcedtest; do
    python3 "experiment/give/$f.py" "$a" > "$dir/$f.log"
    cmp "$dir/$f.log" "experiment/give/raw/$f.log"
    echo "verified $f"
done
(cd experiment/give && python3 gramrank.py) > "$dir/gramrank.log"
cmp "$dir/gramrank.log" experiment/give/raw/gramrank.log
echo "verified rational and modular ranks from supplied Gram matrix"
cd "$dir"
for f in local4 frontier fit_second; do
    python3 "theory/$f.py" > "$f.log"
    cmp "$f.log" "theory/$f.log"
    echo "verified $f"
done
cat fitproof.log gramrank.log frontier.log
echo "Scratch logs $dir"
