#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c PARTS.sha256
cat D3.part-* > ORIGINAL_HARD_D3_PROJECTED_SIGN_EXACT.tar.xz
sha256sum -c ARCHIVES.sha256
