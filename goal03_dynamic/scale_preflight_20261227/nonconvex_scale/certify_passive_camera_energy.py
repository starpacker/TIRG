"""Exact rational uniform lower on observed passive density over Gaussian camera-energy shells.
No physical KL upper by itself. Original camera A, mref q=2.974+K."""
from fractions import Fraction as F
from math import isqrt,factorial
from collections import defaultdict
import json
from pathlib import Path
from certify_fixed_witness_linear_fee import ex
keys=[(x,y,z)for x in range(-3,4)for y in range(-3,4)for z in range(-3,4)if x*x+y*y+z*z<=9]
ks={k:9*sum(a*a for a in k)for k in keys};S=set(keys);m=F(1487,500);alpha=m-1;N=len(keys);T=F(2,125);vis=[(1,0,0),(1,1,0),(1,2,0)];modes=vis+[tuple(-a for a in k)for k in vis];vs=set(modes);q={k:m+ks[k]for k in keys};vhi={k:1/q[k]for k in keys}
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def sqrtup(x,D=10**8):return F(isqrt((x.numerator*D*D)//x.denominator)+1,D)
def floor_grid(x,D=10**15):return F(x.numerator*D//x.denominator,D)
def ceil_grid(x,D=10**15):return -floor_grid(-x,D)
def normpoly(a,n):
    terms={k:a[i%3]for i,k in enumerate(modes)};P=terms
    for _ in range(n-1):
        out=defaultdict(F)
        for k,v in P.items():
            for j,w in terms.items():out[plus(k,j)]+=v*w
        P=dict(out)
    return sum(v*v for v in P.values()),sum(9*sum(i*i for i in k)*v*v for k,v in P.items())
def run():
    Vlo=sum(v for k,v in vhi.items()if k not in vs);Vhi=sum(vhi.values());Qlo=F(N-6);Qhi=F(N)
    amin=alpha-Vhi/2;amax=alpha-Vlo/2
    pair=defaultdict(F)
    for i,v in vhi.items():
        for j,w in vhi.items():pair[plus(i,j)]+=v*w
    # exact rank3 C norm constant at largest variance (positive component)
    rank3=sum(vhi[i]*pair.get(minus(k,i),F(0))for k in keys for i in keys)/6
    qClo=min(a*b for a in [amin,amax]for b in [Qlo,Qhi]);c2const=max(amin**2,amax**2)*Vhi+rank3
    W0=-alpha*N/2+N*Vlo/4+qClo/2-c2const/4;H0=min(alpha*V/2-V*V/8 for V in [Vlo,Vhi])
    scoeff=N/F(4)-Qhi/4-max(amin**2,amax**2)/4+min(a*V for a in [amin,amax]for V in [Vlo,Vhi])/4-Vhi**2/8
    qcoeff=amin/2;quart=-(F(1,12)+5*Vhi/48)
    # exact normalizer bound by quartic radial tangent, previously selected 3.71
    s0=F(371,100);ch=alpha/2-s0/12;cH=s0*s0/24;prod=ex(cH)[1]
    for k in keys:
        a=1-2*ch/q[k];assert a>0;prod*=sqrtup(1/a,10**18)
    Zhi=prod
    cells=[]
    for i in range(40):
        for j in range(40-i):
            cells.append([F(i+1,40),F(j+1,40),F(40-i-j,40)])
    rows=[]
    for E in [15,20,30,40,50,60]:
        low=None
        for p in cells:
            a=[sqrtup(F(E)*p[i]/q[k])for i,k in enumerate(vis)];s=2*sum(x*x for x in a);qs=2*sum(x*x*q[k]for x,k in zip(a,vis));A4,D4=normpoly(a,2);A6,_=normpoly(a,3)
            H=H0+min(amin/2,0)*s-A4/24
            W=W0+min(scoeff,0)*s+min(qcoeff,0)*qs+quart*A4-D4/16-A6/144
            t=H+T*W
            if low is None or t<low:low=t
        # Evaluate conservative rounded lower exponent exactly; exp series 100 terms valid because arguments small.
        low=floor_grid(low);assert abs(low)<100
        ratio=floor_grid(ex(low)[0]/Zhi)
        # proper complex 15 independent whitened coordinates, stationary OU observed reference only
        tail=ex(F(-E))[1]*sum(F(E**j,factorial(j))for j in range(15));tail=ceil_grid(tail)
        rows.append(dict(energy=E,lower_exponent_before_Z=str(low),ratio_lower=str(ratio),ratio_lower_decimal=float(ratio),reference_tail_upper=float(tail)))
        print(rows[-1],flush=True)
    out=dict(scope='exact rational uniform lower bound actual passive noisy camera density/reference OU over energy shells, conditional Gaussian Jensen, no observed response or KL yet',mass=str(m),cells=len(cells),Z_upper=float(Zhi),Vlo=float(Vlo),Vhi=float(Vhi),rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
