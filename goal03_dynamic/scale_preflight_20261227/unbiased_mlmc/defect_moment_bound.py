"""Exact-rational Gaussian chaos norms for linearly exact implicit EXP defect.
Active true-density radius transfers moments; arithmetic approximations conservatively rounded."""
import sys,json,itertools,math
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'mass_tangent_development'))
from mass_tangent import keys,K
ks=[tuple(map(int,x))for x in keys];K=[int(x)for x in K];N=len(ks)
idx={k:i for i,k in enumerate(ks)}
Q=[F(1487,500)+k for k in K];v=[1/x for x in Q];V=sum(v)
g=F(1,50);b=F(103,125);cb=b+b**3/6;c1=F(1487,500)-1-b*b/2
d=c1-V/2
def plus(i,j):return tuple(a+b for a,b in zip(ks[i],ks[j]))
def sub(i,j):return tuple(a-b for a,b in zip(ks[i],ks[j]))
def ker(k,i,j):return g*(K[i]+K[j]-K[k])/2-b/2
V2=defaultdict(F)
for i,a in enumerate(v):
    for j,c in enumerate(v):V2[plus(i,j)]+=a*c
V3k=[]
for k in ks:
    V3k.append(sum(v[i]*V2[tuple(a-b for a,b in zip(k,ks[i]))]for i in range(N)))
z=idx[(0,0,0)]
meanO=sum((g*K[i]-b/2)*v[i]for i in range(N))-cb
d2=F(0);j1=F(0);j2=F(0);L2deg2=F(0)
for k in range(N):
    for i in range(N):
        dd=sub(k,i)
        j2+=V2[dd]/2
        j=idx.get(dd)
        if j is not None:
            a=ker(k,i,j);d2+=2*a*a*v[i]*v[j];j1+=4*a*a*v[j];L2deg2+=2*a*a*v[i]*v[j]*(Q[i]+Q[j])**2
# D_unc = centered defect + q0*b in zero mode. B mean centered, derivative same.
D=[(meanO+Q[z]*b)**2,d*d*V,d2,sum(V3k)/6]
B=[meanO**2,sum((d-Q[i])**2*v[i]for i in range(N)),d2,sum(V3k)/6]
J=[N*d*d,j1,j2]
Lap=[(-N*b+2*g*sum(K))**2,N*N*V]
Dcenter=[meanO**2,*D[1:]]
count=defaultdict(int)
for i in range(N):
    for j in range(N):count[plus(i,j)]+=1
L3=F(0)
for k in ks:
    for i,ki in enumerate(ks):
        diff=tuple(a-b for a,b in zip(k,ki))
        L3+=3*Q[i]*V2[diff]+6*v[i]*count[diff]
L0D=[F(0),sum(d*d*Q[i]*Q[i]*v[i]for i in range(N)),L2deg2,L3/6]
# exact Gaussian squared Hilbert-valued chaos masses; use upward 1e-10 decimal on roots.
def upper_sqrt(a):
    n=10**10; x=math.isqrt((a.numerator*n*n)//a.denominator)
    if F(x*x,n*n)<a:x+=1
    return F(x,n)
def moment(arr,p):
    # physical active ||r||_2 <=1.087; use 1.09^(1/p) <= 1.09 to avoid fractional outward rounding.
    # hypercontractivity per chaos at 2p, powers sqrt(2p-1).
    r=upper_sqrt(F(2*p-1));return F(109,100)*sum(upper_sqrt(a)*r**j for j,a in enumerate(arr))
assert F(109,100)**2>1+F(4252,10000)**2
rows=[]
for p in (2,4,8,12):
    LD=moment(L0D,p)+moment(J,2*p)*moment(Dcenter,2*p)
    # a^-1<1.4 at h<=.004 (qmax<84), W>=.8. use exact rational outward constants.
    Cd=F(7,5)*LD/2
    Cm=F(7,5)*upper_sqrt(F(2*(p-1),3))*moment(J,p)
    Cp=F(p*(p-1))*F(2)**(p-4) if p>=3 else F(1)
    K0=max(2*Cd,Cm,2*upper_sqrt(Cp/p)*Cm)
    Kx=K0*upper_sqrt(F(5,4))
    rows.append(dict(p=p,DD_p=float(moment(J,p)),DD_2p=float(moment(J,2*p)),B_2p=float(moment(B,2*p)),LD_p=float(LD),L0D_p=float(moment(L0D,p)),Dcenter_2p=float(moment(Dcenter,2*p)),Cd=float(Cd),Cm=float(Cm),K_state=float(Kx),K_state_exact=str(Kx)))
out=dict(scope='original active physical stationary law moment transfer, exact rational Gaussian chaos norm and conservative strong order-one state bound for exact linearly implicit EXP solve, no tangent/numeric/physical KL acceptance',density_radius=.4252,gaussian_l2={k:[str(x)for x in a]for k,a in [('D',D),('B',B),('DD',J),('lapD',Lap),('Dcenter',Dcenter),('L0D',L0D)]},gaussian_l2_squared_approx={k:[float(x)for x in a]for k,a in [('D',D),('B',B),('DD',J),('lapD',Lap),('Dcenter',Dcenter),('L0D',L0D)]},active_bounds=rows)
(here/'defect_moment_bound.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
