from pathlib import Path
import sys,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research214'))
from new import radial,R,iv,low,up
for F in [575,600,625,650,675,684,700,750,800]:
 a=R('1e-7')*F*F
 r=min(64*radial.excess(i)/(a-R(i)/100000) for i in [int(F*F*.01*s) for s in [.8,.9,.95,.97]])
 z=max(R(i)/100 for i in range(1,2000) if low(R(i)/100)>r/2)
 b=iv.sqrt(6)
 hit=up(z-b)+up(z+b)+R('1.43e-10')
 lam=a/2
 print(F,r.b,hit.b,flush=True)
