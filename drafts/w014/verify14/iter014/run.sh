#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if test -f MANIFEST;then sha256sum --quiet -c MANIFEST;fi
python gauss.py
python transfer.py
python psd.py
python flow.py
python budget.py
python cross.py
(cd basis;python population.py)
python burn.py
python central.py
python outer.py
if [ "${1:-}" = "--full" ];then
 test ! -e steady
 unzip -q TIRG_Steady_Integrator.zip
 (cd steady;bash run.sh)
 python films.py
 python stress.py
fi
