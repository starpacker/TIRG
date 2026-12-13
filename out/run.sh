set -eu
export OPENBLAS_NUM_THREADS=1
(cd steady; sha256sum --quiet -c MANIFEST; unzip -oq TIRG_Phase03_Fixed_Drive_Closeout.zip -d f; cd f; sha256sum --quiet -c refresh_audit/direction_bridge/SPLIT_FIELD_SHA256)
for i in gauss logistic sharp independent core finite certify alt spatial axis anchor perturb transfer orientation field middle; do
 python "$i.py" > "$i.log"
 tail -1 "$i.log"
done
