#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c PARTS.sha256
cat THERMAL.part-* > ORIGINAL_THERMAL_STATIC_LINK_EXACT.tar.xz
sha256sum -c ARCHIVES.sha256
