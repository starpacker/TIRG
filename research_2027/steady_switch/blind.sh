#!/bin/sh
set -eu
kind=$1
case "$kind" in
 lab|field) ;;
 *) exit 1 ;;
esac
python seal.py "$kind"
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
