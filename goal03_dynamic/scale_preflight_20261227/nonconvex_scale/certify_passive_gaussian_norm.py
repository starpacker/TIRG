"""Independent complete input momentum counts and rational final density/norm allowance.
C coefficients use audited conservative binary rounding allowances; no camera KL certificate."""
import numpy as np,json,math,sys
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
keys=[(x,y,z)for x in range(-3,4)for y in range(-3,4)for z in range(-3,4)if x*x+y*y+z*z<=9];K=[9*sum(a*a for a in k)for k in keys]
d=13;N=2*d+1;A=np.zeros((5,N,N,N),dtype=np.int64);A[0,d,d,d]=1
# Unordered multisets: unbounded-knapsack recurrence over each mode in turn.
def shift(a,k):
    out=np.zeros_like(a);sl1=[];sl2=[]
    for v in k:
       if v>=0:sl1.append(slice(v,N));sl2.append(slice(0,N-v))
       else:sl1.append(slice(0,N+v));sl2.append(slice(-v,N))
    out[tuple(sl1)]=a[tuple(sl2)];return out
for k in keys:
    for r in range(1,5):A[r]+=shift(A[r-1],k)
def get(A,k):return int(A[k[0]+d,k[1]+d,k[2]+d])
count2=sum(get(A[2],k)for k in keys);count4=sum(get(A[4],k)for k in keys)
count6=sum(get(A[3],tuple(a+b for a,b in zip(i,j)))for i in keys for j in keys)
# C top6 iterates all i and sorted A3 with retained intermediate j; sign symmetry makes same count.
tag='_m175' if len(sys.argv)>1 and sys.argv[1]=='1.75' else '';r=json.loads((here/f'passive_hodge_R1_gaussian{tag}.json').read_text())
assert [count2,count4,count6]==[r['count2'],r['count4'],r['count6']]
m=F(7,4) if tag else F(3,2);v=sum(1/(m+k)for k in K);e=3*(m-1)**2/2-(m-1)*v/2+v*v/8
# exact rational exp upper.
t=F(1);s=t
for j in range(1,80):t*=e/j;s+=t
t*=e/80;s+=t/(1-e/81)
sup=s
# Output decimals printed rounded; inflate each by 1e-12 and entire positive accumulation by 1e-6 as in C.
# C coefficient error margins were applied before squaring.
mass=sum(F(str(v))+F(1,10**12)for v in r['upper_ranks'])*F(1000001,1000000)
# upper rational square root with denominator 1e9
def sqrtup(v):
    D=10**9;r=math.isqrt((v.numerator*D*D)//v.denominator)
    return F(r+1,D)
ga=sqrtup(mass);mu=sqrtup(mass*sup)
# all Wick ranks: L4 ≤ sum 3^(d/2)||rank||2 over γ; use density ratio^{1/4}.
four=sum(3**d*sqrtup((F(str(v))+F(1,10**12))*F(1000001,1000000))for d,v in enumerate(r['upper_ranks']))
mu4=four*sqrtup(sqrtup(sup))
out=dict(scope='independent momentum counts and rational final Gaussian comparison enclosure; conditional on C coefficient/rounding allowances described in proof',counts=[count2,count4,count6],gamma_mass_upper=str(mass),density_sup_upper=float(sup),gaussian_RMS_upper=str(ga),mu_R1_RMS_upper=str(mu),mu_R1_L4_upper=float(mu4))
(here/f'certify_passive_gaussian_norm{tag}.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
