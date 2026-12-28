"""W quadratic true drift-shift L4 and resulting reference B3 bound."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from mpmath import iv
import math,json,sys
sys.path.insert(0,str(Path(__file__).parent.parent))
from mh_augmented_direction_covariance import W,K
from mh_weak_B_short_time_selection import C,tri
iv.dps=45
h=F(1,1000);s=[1/(F(int(k))+F(18,10))for k in K];vx=sum(s)
spec={tuple(int(x)%13 for x in k):z for k,z in zip(W,s)};P={(0,0,0):F(1)}
for j in range(3):
 Z=defaultdict(F)
 for p,a in P.items():
  for q,b in spec.items():Z[tuple((x+y)%13 for x,y in zip(p,q))]+=a*b
 P=Z
def I(x):return iv.mpf(x.numerator)/x.denominator
def dl(i):
 # δ_k= -h/6 (3vx x_k + :x³:_k). Vector Mehler 2→12.
 a=(h*vx/2)**2*s[i];b=(h/6)**2*6*P[tuple(int(x)%13 for x in W[i])]
 return iv.sqrt(I(11*a+11**3*b))
def xl(i):
 # All triad frequencies nonzero proper complex Gaussian: E|X|^12=6! s^6.
 return iv.sqrt(I(s[i]))*iv.power(iv.mpf(720),iv.mpf(1)/12)
dr=[1-h*(F(k)+F(17,10))for k in (9,18,45)]
cc=[C[l]*sum((dr[(l+1)%3]*dr[(l+2)%3])**j*dr[l]**(3-j)for j in range(4))/4 for l in range(3)]
z=iv.mpf(0)
for t in tri:
 for l in range(3):
  r,p,q=t[l],t[(l+1)%3],t[(l+2)%3]
  z+=I(abs(cc[l])/len(tri))*xl(r)*dl(p)*dl(q)
L=json.loads((Path(__file__).parent/'SPATIAL_L4.json').read_text())
ab=iv.sqrt(iv.mpf(L['A_L4_upper'])*iv.mpf(L['B_L4_upper']))*I(h/24)
out=dict(scope='strict W quadratic shift L4 via per-Fourier vector Mehler + Holder; B3 reference bound using certified L4 spatial factors',Wq_L4_upper=math.nextafter(float(z.b),math.inf),Wq_times_reference_B3_L2_upper=math.nextafter(float((z*ab).b),math.inf),mode_delta_L12_upper=[math.nextafter(float(dl(i).b),math.inf)for i in tri[0]],source_variance=float(vx))
print(out);(Path(__file__).parent/'WQ_BOUND.json').write_text(json.dumps(out,indent=2)+'\n')
