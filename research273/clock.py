from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research214'))
from new import radial,R,iv,up,low
for j in range(8,31,2):
 t=R(j)/10
 r=min(radial.excess(k)/(t/64-R(k)/100000) for k in [int(j*156.25*a/100) for a in [80,85,90,92,94,96,98]])
 z=max(R(i)/100 for i in range(100,1600) if low(R(i)/100)>r/2)
 h=iv.sqrt(2*t)
 p=up(z-h)+up(z+h)
 print(j,r.b,p.b,flush=True)
