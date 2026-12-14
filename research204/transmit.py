from pathlib import Path
root=Path(__file__).resolve().parents[1]
import sys
sys.path.insert(0,str(root/'research203'))
from check import improved
print(improved('.000017416'))
sys.path.insert(0,str(root/'research178'))
from cert import bound
bound('.00218331','1.9845','4.2986',290,'.088',290)
exec((root/'research176/risk.py').read_text().split('if __name__')[0])
for j in (161,163,162):
 print(j,(odd if j%2 else even)(j,1-R('.00218331')),flush=True)
