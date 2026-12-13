set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
if test -e MANIFEST; then sha256sum --quiet -c MANIFEST; fi
unzip -qo TIRG_Phase03_Fixed_Drive_Closeout.zip -d f
(cd f && sha256sum --quiet -c refresh_audit/direction_bridge/SPLIT_FIELD_SHA256)
python source_audit.py
bash recovery012/run.sh >recovered.log
for i in cert verify stress replay half; do python "$i.py" > "$i.log"; tail -2 "$i.log"; done
