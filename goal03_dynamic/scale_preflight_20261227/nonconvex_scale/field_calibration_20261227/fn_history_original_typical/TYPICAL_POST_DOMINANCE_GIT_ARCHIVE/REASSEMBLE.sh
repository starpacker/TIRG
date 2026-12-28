#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c PARTS.sha256
cat EXP_SOURCE.part-* > EXPONENTIAL_GATE_ORIGINAL_EXACT.tar.xz
cat EXP_BAND.part-* > ORIGINAL_EXP_SIGNED_BAND_EXACT.tar.xz
cat M_GATE.part-* > ORIGINAL_M_GATE_OVERLAP_EXACT.tar.xz
cat PHASE.part-* > ORIGINAL_OBSERVED_PHASE_EXACT.tar.xz
sha256sum -c ARCHIVES.sha256
