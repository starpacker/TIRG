set -eu
cd iter010
dst=../work010/iter010
mkdir -p "$dst"
cp $(ls *.py|grep -Ev '^(gen|alternate|cross).py$') *.md *.hpp joint.cpp moments.cpp flux.cpp *.jsonl *.npz *.txt *.npy *.zip values.bin moments.bin path.bin.gz joint.gz build.sh buildjoint.sh run.sh moments.sh *.log "$dst"
