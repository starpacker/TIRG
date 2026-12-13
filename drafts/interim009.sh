set -eu
cd iter009
cp $(ls *.py|grep -Ev '^(check_order|opt).py$') *.md *.hpp *.cpp *.jsonl *.npz sources.txt dual.txt order*.txt *.npy *.zip values.bin mom.bin path.bin.gz ramp.gz run.sh *.log ../save009/iter009
