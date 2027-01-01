#!/bin/sh
set -eu
kind=$1
case "$kind" in
 t4) python t4.py ;;
 t8) python t8.py ;;
 field) python seal.py field ;;
 sound|electric|pitot) python alternate.py "$kind" ;;
 *) exit 1 ;;
esac
(
 cd "private/$kind"
 cp ../../predict.py .
 python -I predict.py "$kind"
 if [ "$kind" = field ]; then
    cp ../../band.py .
    python -I band.py
    cp band.csv ../../field_band.csv
 fi
 cp pred.csv "../../${kind}_pred.csv"
)
