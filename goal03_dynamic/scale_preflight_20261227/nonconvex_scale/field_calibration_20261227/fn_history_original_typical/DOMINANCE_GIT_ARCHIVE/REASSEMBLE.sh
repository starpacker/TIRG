#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c PARTS.sha256
cat FORM.part-* > ORIGINAL_SOURCE_AWARE_FORMS_EXACT.tar.xz
cat GRID.part-* > ORIGINAL_R3_SIGNED_DOMINANCE_GRID.tar.xz
sha256sum -c ARCHIVES.sha256
