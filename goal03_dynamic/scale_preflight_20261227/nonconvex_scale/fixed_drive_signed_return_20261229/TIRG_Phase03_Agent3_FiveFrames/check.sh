#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
prev=$(cd "${TIRG_CURRENT:-../TIRG_Phase03_Agent3_Current}" && pwd)
joint=$(cd "${TIRG_JOINT:-../TIRG_Phase03_Agent3_Joint}" && pwd)
export TIRG_CURRENT="$prev" TIRG_JOINT="$joint"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c SHA256SUMS
bash "$joint/check.sh"
price() {
    python3 -B vector/price.py "$prev/core" "$joint/core/lag.txt" "$joint/core/slope.txt" "$1/pairing.log" "$1/orbit.log"
}
price vector
python3 -B vector/contrast.py
python3 -B competition/check.py
python3 -B feedback/check.py
python3 -B feedback/recovery.py
if [[ "${1:-}" != "--full" ]]; then exit 0; fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
options=(-std=c++17 -O3 -ftrapv -fno-fast-math -ffp-contract=off -I"$prev/core")
# Rebuild s5: the first column is independent of the other two solves.
(
   cd "$tmp"
   python3 -B "$prev/core/coef.py" >constants
   for name in source product operator; do
       g++ "${options[@]}" "$prev/core/$name.cpp" -o "$name"
       "./$name"
   done
   PYTHONPATH="$prev/core" python3 -B - <<'PY'
import numpy as np
from solve import solve, load
s=solve(load("rhs")[0])
from hashlib import sha256
assert sha256(s.astype('<f8').tobytes()).hexdigest() == 'f60b096e620cda2d6ddad19fdcfb275e7e803390adf175d52ee6d23da00b4f7f', 'Recompute both Joint residuals with the same trial before changing the stored digest'
z=np.zeros_like(s)
np.stack([s,z,z],axis=1).tofile("coef")
PY
   for name in pairing orbit; do
       g++ "${options[@]}" "$here/vector/$name.cpp" -o "$name"
       "./$name" | tee "$name.log"
   done
)
price "$tmp"
g++ "${options[@]}" "$joint/signed/mom.cpp" -o "$tmp/mom"
"$tmp/mom" >"$tmp/gram"
export GRAM="$tmp/gram"
bash peano/check.sh
export PYTHONPATH="$here/peano:$prev/alt:$joint/signed"
python3 -B vector/contrast.py --source --range
