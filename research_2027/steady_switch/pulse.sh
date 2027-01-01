#!/bin/sh
set -eu
case "$1" in
  early|pulse|middle|remaining) ;;
  *) exit 1 ;;
esac
python pulse_source.py "$1"
(
  cd "private/$1"
  cp ../../pulse.py .
  python -I pulse.py "$1"
  cp pred.csv "../../${1}_pred.csv"
)
