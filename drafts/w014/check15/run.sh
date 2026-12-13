#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if test -f MANIFEST;then sha256sum -c --quiet MANIFEST;fi
echo 'cdd5b692c071e822b03c677529ab978534666bc44b79e21b1c5b282c6195c625  basis/TIRG_D_ITER_014.zip'|sha256sum -c -
for f in gaussian wick ouclock replica limit;do python "$f.py";done
if [ "${1:-}" = "--full" ];then
 test ! -e prior
 test ! -e iter014
 unzip -q basis/TIRG_D_ITER_014.zip
 mv iter014 prior
 (cd prior; sha256sum -c --quiet MANIFEST;unzip -q TIRG_Steady_Integrator.zip;cd steady;sha256sum -c --quiet MANIFEST;unzip -q TIRG_Phase03_Fixed_Drive_Closeout.zip -d f;cd f;sha256sum -c --quiet refresh_audit/direction_bridge/SPLIT_FIELD_SHA256)
 python real.py
fi
