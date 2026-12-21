"""Pointwise three-axis expansion and integration of the entire cubic upper polynomial."""
from fractions import Fraction as F
from math import factorial as fac,comb,ceil,prod
from itertools import product
from functools import lru_cache
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'channel'))
from orbit import moments,interpolate,s,up,q,area,UNIT
Q=q[2]
L=q[3]
@lru_cache(None)
def zero(l):
    # Conditional on the six independent D squared moduli. For l=1,2
    # the diagonal and off-diagonal contractions of V_i suffice.
    # V_i has four D^4 terms, V_j and V_i share exactly two.
    v=F(1)/(48*L*Q*Q)
    if l==1:return 3*8*v
    if l==2:
        diag=4*24+12*2**2
        cross=2*24+14*2**2
        return (3*2*diag+6*cross)*v**2
    if l==0:return F(1)
    from orbit import early_moment
    return early_moment(0,0,2*l)
@lru_cache(None)
def maximum(n,prec,l):
    if not l:return F(1)
    return sum((-1)**(j-1)*comb(n,j)*fac(l)/(j*prec)**l for j in range(1,n+1))
@lru_cache(None)
def lin(l,z):
    if not l:return F(1)
    # Sum four independent copies inside one direction.
    seq=[]
    for i in range(l+1):
        expr=sum(comb(i,j)*8**j*fac(j)*fac(2*i-j)/
                (L**j*Q**(2*i-j)*z**(i-j)) for j in range(i+1))
        seq.append(expr/(96**i*fac(i)))
    C=[F(1)]+[F()]*(l)
    for k in range(4):
        C=[sum(C[j]*seq[i-j] for j in range(i+1)) for i in range(l+1)]
    return 3*C[l]*fac(l)
@lru_cache(None)
def quad(l,z):
    if not l:return F(1)
    ans=[]
    for t in (F('1.5'),F(2),F('2.5'),F(3)):
        a=(2+t+1/t)/384
        b=(2+2/t)/(384*z)
        ans.append(sum(comb(l,j)*maximum(12,L,j)*a**j*maximum(6,Q,l-j)*b**(l-j) for j in range(l+1)))
    return min(ans)
@lru_cache(None)
def moment(k,l,z):
    if k==0:return zero(l)
    if k==1:return lin(l,z)
    return quad(l,z)
@lru_cache(None)
def norm(k,z,inv):
    assert inv>0
    n=ceil(1/(2*inv))
    assert n<=20
    lo=2*n-2
    a=(1-lo*inv)/2
    val=up(moment(k,n-1,z),inv-a)*up(moment(k,n,z),a)
    if k==1:
        for j in range(n+1,max(4,n+1)):
            val=min(val,up(moment(k,j,z),F(1,2*j)))
    return val
@lru_cache(None)
def radial(m,r,e):
    # z <= [(45+e)/(18+e)]^(2/r).  Jensen gives a joint radius.
    t=(45+e)/(18+e)
    z=F(int(float(t)**float(2/r)*1000),1000)
    while z**r.numerator>t**(2*r.denominator):z-=F(1,1000)
    assert z>=1 and r>=2
    return z,up(interpolate(moments[e],r)/(18+e),F(m)/r)
def price(idx):
    m=sum(k*i for k,i in enumerate(idx))
    a=sum(idx[:3])
    if not m:return up(zero(1)*zero(2),F(1,2)),None
    out=[]
    for r in sorted(set([F(j,2) for j in range(4,29)]+[F(24,5),F(120,19)])):
        if r<m or (r==m and a):continue
        inv=(1-m/r)/a if a else F()
        if a and inv<F(1,20):continue
        for e in (F('.1'),F(1)):
            z,v=radial(m,r,e)
            C=up(F(4,27*384)/z,F(1,2))
            cost=v*C**idx[3]*prod(norm(k,z,inv)**i for k,i in enumerate(idx[:3]) if i)
            out.append((cost,[str(r),str(e),str(z),str(inv)]))
    return min(out)
def main():
    assert __debug__
    terms=[]
    total=0
    for x in product(range(4),repeat=4):
        if sum(x)!=3:continue
        v,choice=price(x)
        p=v*6/prod(fac(i) for i in x)
        terms.append(dict(degrees=x,allocation=choice,cost=s.out(p)))
        total+=p
    early=s.rt(total,3)
    return dict(early_upper=s.out(early),third_moment=s.out(total),terms=terms,
        with_original_late=s.out(early*F('19.06876105294')*area()*UNIT))
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
