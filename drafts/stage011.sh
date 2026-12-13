#!/bin/bash
set -euo pipefail
cd iter011
dest=../stage011/iter011
cp *.cpp *.hpp *.sh *.md *.py *.txt *.log *.zip *.jsonl *.npz *.npy path.bin.gz joint.gz ints.bin grid.gz "$dest/"
cd "$dest"
rm -f head.sha partial.log preflight.log MANIFEST
sha256sum * >../hashes
mv ../hashes MANIFEST
cd ..
zip -q -6 ../TIRG_D_ITER_011.zip iter011/*
unzip -tq ../TIRG_D_ITER_011.zip
sha256sum ../TIRG_D_ITER_011.zip
