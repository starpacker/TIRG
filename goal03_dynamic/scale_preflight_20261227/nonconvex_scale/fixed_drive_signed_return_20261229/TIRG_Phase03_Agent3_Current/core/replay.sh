#!/usr/bin/env bash
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
run_all () {
python -B "$src"/coef.py > constants
for prog in operator source product extend check lag pressure_op pressure; do
  g++ -std=c++17 -O2 -ffp-contract=off -fno-fast-math -ftrapv "$src"/"$prog".cpp -o "$prog"
done
g++ -std=c++17 -O2 -ffp-contract=off -fno-fast-math -ftrapv "$src"/../dual/trial.cpp -o trial
./operator
./source
./product
verify () {
    python -B "$src"/solve.py
    ./extend
    python -B "$src"/refine.py
    ./check "$1"
}
verify static
./trial
python -B "$src"/../dual/check.py
./lag
verify joint

python -B "$src"/pressure.py prepare
./pressure_op
python -B "$src"/pressure.py trial
./pressure
}
run_all 2>&1 | tee replay.log
python -B "$src"/ledger.py replay.log
