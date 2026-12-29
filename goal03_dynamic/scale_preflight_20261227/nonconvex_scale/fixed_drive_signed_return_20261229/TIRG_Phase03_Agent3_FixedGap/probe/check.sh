#!/bin/bash
set -eu
src="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cp "$src/constants" .
g++ -std=c++17 -O3 "$src/wick_basis.cpp" -o basis
./basis 5
python -u "$src/stationary.py"
for d in 3 4; do
    ./basis "$d"
    python -u "$src/propagate.py" "$d"
done
