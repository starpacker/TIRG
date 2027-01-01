#!/bin/sh
set -eu
python clock_inputs.py
(
 cd private/clock
 cp ../../sync.py .
 python -I sync.py
 cp clock_pred.json ../..
)
