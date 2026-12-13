set -eu
cd "$(dirname "$0")"
sha256sum -c MANIFEST
unzip -qo TIRG_Phase03_Fixed_Drive_Closeout.zip -d f
(cd f && sha256sum --quiet -c refresh_audit/direction_bridge/SPLIT_FIELD_SHA256)
python check.py
