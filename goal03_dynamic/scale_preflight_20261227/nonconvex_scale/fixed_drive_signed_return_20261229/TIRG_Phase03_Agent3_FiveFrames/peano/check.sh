#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
previous="${TIRG_CURRENT:-../../TIRG_Phase03_Agent3_Current}"
joint="${TIRG_JOINT:-../../TIRG_Phase03_Agent3_Joint}"
tempdir=$(mktemp -d)
trap 'rm -rf "$tempdir"' EXIT
options=(-std=c++17 -O3 -fno-fast-math -ffp-contract=off -ftrapv -I"$previous/core")
for program in left curl; do
    g++ "${options[@]}" "$program.cpp" -o "$tempdir/$program"
    "$tempdir/$program"
done
g++ "${options[@]}" "$joint/signed/force.cpp" -o "$tempdir/force"
"$tempdir/force"
if [[ -z "${GRAM:-}" ]]; then
    g++ "${options[@]}" "$joint/signed/mom.cpp" -o "$tempdir/mom"
    "$tempdir/mom" > "$tempdir/gram"
    export GRAM="$tempdir/gram"
fi
export PYTHONPATH="$joint/signed:$previous/alt"
python3 -B certificate.py
