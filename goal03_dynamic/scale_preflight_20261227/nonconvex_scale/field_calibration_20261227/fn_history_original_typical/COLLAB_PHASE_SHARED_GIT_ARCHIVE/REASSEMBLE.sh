#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c PARTS.sha256
cat PHASE_SHARED.part-* > ORIGINAL_PHASE_SHARED_EXACT.tar.xz
cat COLLAB_MIXING.part-* > TIRG_Phase03_mixing.zip
sha256sum -c ARCHIVES.sha256
