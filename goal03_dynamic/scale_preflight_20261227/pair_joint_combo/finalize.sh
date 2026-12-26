#!/bin/bash
set -euo pipefail
base=/tmp/tirg-scale-preflight-20261227
work=$base/pair_joint_combo
# wait for exact counts and completed streams (rank8 completion marker written only after close and size check)
while [[ ! -f "$base/band144/head.json" || ! -f "$work/compact8.json" ]]; do sleep 10; done
cd /tmp/tirg-active
python -B - <<'PY'
import json
a=json.load(open('/tmp/tirg-scale-preflight-20261227/band144/head.json'))
b=json.load(open('goal03_dynamic/density_high/checked.json'))['source']
assert a==b
print('144 source metadata PASS',flush=True)
PY
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B goal03_dynamic/density_band/product.py "$base/band144"
python -B - <<'PY'
import json
a=json.load(open('/tmp/tirg-scale-preflight-20261227/band144/result.json'))
b=json.load(open('goal03_dynamic/density_high/checked.json'))['gram']
assert a==b
print('144 exact matrix hash PASS',a['matrix_sha256'],flush=True)
PY
cd "$work"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B grid_compact.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B price_combo.py
