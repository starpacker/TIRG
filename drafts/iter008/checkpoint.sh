#!/bin/bash
set -eu
mkdir -p ../save008/iter008
cp $(ls *.py|grep -v '^aux.py$') *.md *.hpp *.cpp *.jsonl *.npz *.txt *.npy *.zip values.bin mom.bin path.bin.gz ramp.gz *.sh *.log ../save008/iter008
