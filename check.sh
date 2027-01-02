#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -c 'import sys;sys.exit(not __debug__)'
sha256sum -c --quiet SHA256SUMS
scratch=$(mktemp -d)
for f in ownership metrics ties; do
 python3 code/$f.py . > "$scratch/$f.txt"
 cmp "results/$f.txt" "$scratch/$f.txt"
 echo "verified $f"
done
for f in pins index_check; do
 python3 theory/$f.py > "$scratch/$f.log"
 cmp "theory/$f.log" "$scratch/$f.log"
 echo "verified $f"
done
(cd experiment/give && python3 gramrank.py) > "$scratch/gramrank.log"
cmp experiment/give/raw/gramrank.log "$scratch/gramrank.log"
echo 'PASS: synthetic cases, aggregate checks and stored Gram data.'
