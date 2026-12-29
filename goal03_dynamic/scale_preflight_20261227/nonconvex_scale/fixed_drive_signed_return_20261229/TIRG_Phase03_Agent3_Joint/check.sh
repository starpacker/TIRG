#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
prev="${TIRG_CURRENT:-../TIRG_Phase03_Agent3_Current}"
export TIRG_CURRENT="$(cd "$prev" && pwd)"
sha256sum -c SHA256SUMS
python3 -B - "$TIRG_CURRENT/core" <<'PY'
import sys
from pathlib import Path
for f in Path('.').glob('*/*.py'):
    compile(f.read_text(),str(f),'exec')
PY
python3 -B core/certify.py "$TIRG_CURRENT/core" core/lag.txt core/slope.txt
python3 -B density/price.py "$TIRG_CURRENT/dual"
python3 -B density/envelope.py
python3 -B mean/check.py
python3 -B pulse/check.py
python3 -B signed/ode.py
if [ "${1:-}" = "--full" ];then
  bash core/replay.sh
  bash signed/check.sh
fi
