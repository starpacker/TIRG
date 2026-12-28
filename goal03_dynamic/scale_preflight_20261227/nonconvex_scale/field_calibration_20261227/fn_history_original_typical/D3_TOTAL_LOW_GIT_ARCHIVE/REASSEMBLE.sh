#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c PARTS.sha256
cat LOW.part-* > ORIGINAL_D3_LOW_TAIL_BAND_EXACT.tar.xz
cat FINITE.part-* > ORIGINAL_D3_TAIL_FINITE_LAG_EXACT.tar.xz
sha256sum -c ARCHIVES.sha256
