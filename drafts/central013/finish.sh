set -euo pipefail
cd iter013
cp ../../iter012/grid.{gz,log,jsonl} .
python validate.py|tee validate.log
date -u|tee -a time.log
