#!/usr/bin/env bash
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
prev="${TIRG_CURRENT:-$src/../../TIRG_Phase03_Agent3_Current}"
prev="$(cd "$prev" && pwd)"
old="$prev/core"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
python -B "$old/coef.py" > constants
build () {
  g++ -std=c++17 -O3 -ftrapv -fno-fast-math -ffp-contract=off -I"$old" "$1/$2.cpp" -o "$2"
}
for x in source product lag operator pressure_op extend;do build "$old" "$x";done
for x in bpoly pair rank fullop couple check_joint;do build "$src" "$x";done
for x in vector weight;do build "$src/../density" "$x";done
./source
cp anchor static
./lag
./product
./pair
./operator
python -B "$old/pressure.py" prepare
./pressure_op
mv extra pressure_keys
mv EL PL
mv EH PH
python -B "$old/solve.py"
./extend
python -B "$old/refine.py"
mv coef jointcoef
./bpoly
./vector jointcoef
./weight bpoly
python -B "$src/../density/price.py" "$prev/dual"
python -B "$src/../density/envelope.py"
verify () {
  python -B "$src/pre.py" prepare
  ./rank 2400 4000
  ./fullop
  python -B "$src/pre.py" trial
  ./couple | tee "$1.txt"
  python -B "$src/solve.py"
  ./extend
  python -B "$src/refine.py"
  python -B -c 'import numpy as np
def first(name):
    return np.fromfile(name,"f8").reshape(-1,3)[:,0]
a=first("coef")
b=first("jointcoef")
assert np.array_equal(a[:11593],b[:11593]) and not a[11593:].any() and not b[11593:].any()'
  ./check_joint | tee -a "$1.txt"
}
verify lag
cp divergence ddiv
cp base dsource
rm direct
verify slope
python -B "$src/certify.py" "$old" lag.txt slope.txt
