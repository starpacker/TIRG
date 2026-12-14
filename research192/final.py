from pathlib import Path
root=Path(__file__).resolve().parents[1]
import sys
sys.path.insert(0,str(root/'research178'))
from cert import bound
bound('.00122385','2.3345','4.40272',308,'.096',305)
bound('.00320589','1.9845','4.2986',290,'.088',290)
exec((root/'research176/risk.py').read_text().split('if __name__')[0])
for u,j in [('.00320589',110),('.00122385',290)]:
 for i in range(j-1,j+3):
  print(u,i,(odd if i%2 else even)(i,1-R(u)))
