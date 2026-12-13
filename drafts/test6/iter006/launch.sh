set -euo pipefail
python prepare.py >prepare.log
bash compile.sh
if test "${1:-}" = --continue;then
 cmp first48.bin <(head -c $(stat -c %s first48.bin) sites.bin)
 cat test.bin >values.bin
 tail -c +$((1+$(stat -c %s first48.bin))) sites.bin | ./tensors >>values.bin
else
 ./tensors <sites.bin >values.bin
fi
