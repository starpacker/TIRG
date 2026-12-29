#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B phase/check.py | diff -u phase/check.txt -
python -B critical/check.py | diff -u critical/checks.txt -
python -B critical/boundary_test.py
python -B dual/check.py
python -B core/ledger.py
for v in anchor stencil chain raw green; do
    python -B "alt/$v.py" | diff -u "alt/$v.txt" -
done
g++ -O2 -std=c++17 -ffp-contract=off -fno-fast-math alt/static.cpp -o "$tmp/static"
"$tmp/static" | diff -u alt/static.txt -
echo 'PASS independent checks'
if [[ "$#" -eq 0 ]]; then
    bash core/replay.sh
elif [[ "$1" == "--quick" ]]; then
    python -B core/ledger.py core/replay.txt
else
    exit 1
fi
