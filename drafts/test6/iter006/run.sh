#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
if [[ -f MANIFEST ]];then sha256sum --quiet -c MANIFEST;fi
python gaussian.py
python analytic004.py
python conditional.py
python real_fourier.py
python population.py
python alternate.py
python detect_product.py
python radial.py
if [[ "${1:-}" == --full ]];then
 if test -e ../f;then echo "Use a clean parent without f";exit 2;fi
 unzip -q TIRG_Phase03_Fixed_Drive_Closeout.zip -d ../f
 (cd ../f && sha256sum -c refresh_audit/direction_bridge/SPLIT_FIELD_SHA256)
 bash build.sh
 python replay.py > replay.jsonl
 python grid.py > grid.log
fi
if [[ "${1:-}" == --full || "${1:-}" == --integrate ]];then
 bash launch.sh
fi
python verify.py
python residual.py
python loss.py
python direct.py
