from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research214'))
from new import radial,R,iv
grid=list(range(400,801,2))+list(range(805,1201,5))+list(range(1210,2001,10))+list(range(2025,4701,25))
with open(Path(__file__).with_name('excess.csv'),'w') as f:
 for k in grid:
  u=64*radial.excess(k)
  assert u>0
  m=int(float(u.b)*1e36)+1
  m+=max(2,m//10**13)
  assert R(m)/10**36>u
  print(k,m,sep=',',file=f,flush=True)
