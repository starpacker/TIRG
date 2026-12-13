#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
if test -f MANIFEST;then sha256sum --quiet -c MANIFEST;fi
python audit_inputs.py
python gauss.py
python test_edges.py
python cert.py
python analytic004.py
python population.py
python finite10.py
python alternate10.py
python prove.py
python independent.py
python affinity.py
python riskcheck.py
if [[ "${1:-}" == --full ]];then
 if test -e ../f;then echo 'Use a clean parent without f';exit 1;fi
 unzip -q TIRG_Phase03_Fixed_Drive_Closeout.zip -d ../f
 (cd ../f && sha256sum --quiet -c refresh_audit/direction_bridge/SPLIT_FIELD_SHA256)
 bash build.sh
 python replay.py >replay.jsonl
 python grid.py >grid.log
fi
if [[ "${1:-}" == --integrate || "${1:-}" == --full ]];then
 bash buildjoint.sh
 python integrate.py
 bash moments.sh
 python direct.py
fi
