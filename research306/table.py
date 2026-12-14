from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research214'))
from new import radial,R,iv
for j in range(31,141):
 a=R(j)/640
 k=j*146
 r=radial.excess(k)/(a-R(k)/100000)
 print(j,r.b,flush=True)
