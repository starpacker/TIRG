#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sha256sum --check SHA256SUMS
test "$(python3 -B -c 'print(__debug__)')" = True
replay() {
    local file=$1 target=$2
    python3 -B "$file.py" >"$work/results"
    diff -u "$target.txt" "$work/results"
    printf 'Verified %s\n' "$file"
}
(
    cd gap
    replay density density
    replay transfer transfer
    replay sectors sectors
    g++ -std=c++17 -O2 -ffp-contract=off -fno-fast-math static_e.cpp -o "$work/static_e"
    "$work/static_e" >"$work/static.txt"
    grep -E '^(only A e |f2 )' "$work/static.txt"
) &
static=$!
(
    cd path
    replay second second
    replay bound bounds
    replay exitbound exit
    replay blocks blocks
    replay tangent tangent
    replay filter filter
    replay multiplier multiplier
    replay strip_check strip
)
(
    cd dual
    replay feedback feedback
    python3 -B certify.py >"$work/dual.txt"
    test "$(grep -c 'margin=' "$work/dual.txt")" = 12
    python3 -B identity.py >"$work/identity.txt"
    echo "Verified orbit bounds and identities"
)
(
    cd scale
    python3 -B check_bridge.py | tail -n 1
)
wait "$static"
echo "Replay complete. No assertion of fixed-gap sign or Gate D."
