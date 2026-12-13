#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
if [[ -f MANIFEST ]];then sha256sum --quiet -c MANIFEST;fi
python gauss.py
python endpoint004.py
python analytic004.py
python conditional.py
python quartic.py
if [[ "${1:-}" == --full ]];then
 if [[ -e ../f ]];then echo "Use --full only in a clean copy without sibling f";exit 2;fi
 unzip -q TIRG_Phase03_Fixed_Drive_Closeout.zip -d ../f
 (cd ../f && sha256sum -c refresh_audit/direction_bridge/SPLIT_FIELD_SHA256)
 bash build.sh
 python replay.py > replay.jsonl
 python grid.py > grid.log
 cmp order_new.txt order.txt
fi
if [[ "${1:-}" == --full || "${1:-}" == --integrate ]];then
 python data.py
 bash integrate.sh
 bash delta.sh
 bash mixed.sh
 bash fisher.sh
fi
python crosscheck.py
python certify.py
python posterior.py
python mixed.py
python sensor.py
python quadrature_check.py | tee independent.log
python sensor_check.py
