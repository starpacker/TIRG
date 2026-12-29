#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
prev="${TIRG_CURRENT:-../../TIRG_Phase03_Agent3_Current}"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -ftrapv -I"$prev/core" force.cpp -o "$tmp/force"
"$tmp/force"
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -I"$prev/core" mom.cpp -o "$tmp/mom"
"$tmp/mom" > "$tmp/gram" 2>"$tmp/log"
cat "$tmp/log"
GRAM="$tmp/gram" PYTHONPATH="$prev/alt" python3 -B gram.py
GRAM="$tmp/gram" PYTHONPATH="$prev/alt" python3 -B slope.py
GRAM="$tmp/gram" PYTHONPATH="$prev/alt" python3 -B hermite.py
GRAM="$tmp/gram" PYTHONPATH="$prev/alt" python3 -B two.py
python3 -B ode.py
