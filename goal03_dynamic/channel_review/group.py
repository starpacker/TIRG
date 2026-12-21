"""Re-price each reported choice of exponents; no use of producer modules."""
from collections import Counter
from fractions import Fraction as F
from math import factorial as f,prod,comb,ceil
from itertools import permutations,product
from functools import lru_cache
from pathlib import Path
import json
assert __debug__
base=Path(__file__).resolve().parent.parent
def read(path):return json.loads((base/path).read_bytes(),parse_float=F)
unit=10**25
def fmt(x):
    u=ceil(x*unit)
    return str(u//unit)+'.'+str(u%unit).zfill(25)
@lru_cache(None)
def root(x,p):
    x,p=F(x),F(p)
    assert x>=0 and p>=0
    if p.denominator==1:return x**int(p)
    if not x:return F()
    a,d=p.numerator,p.denominator
    num=x.numerator**a*unit**d
    den=x.denominator**a
    lo=0
    hi=1<<max(1,(num.bit_length()-den.bit_length()+d)//d)
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**d*den>=num:hi=mid
        else:lo=mid
    assert hi**d*den>=num
    return F(hi,unit)
q0=F('2.974')
qA,qD,qC=(q0+i for i in (9,18,45))

def geometry():
    legs=((1,0,0),(-1,-1,0),(1,2,0))
    rows={tuple(tuple(a[p[i]]*s[i] for i in range(3)) for a in legs)
          for s in product((1,-1),repeat=3) for p in permutations(range(3))}
    assert len(rows)==24
    def positive(i):return max(i)==1 and min(i)==0
    def pair(i):return min(i,tuple(-x for x in i))
    axes={a for a,d,c in rows if positive(a)}
    assert len(axes)==3
    for x in axes:
        r={(pair(d),pair(c)) for a,d,c in rows if a==x}
        assert len(r)==len(set(d for d,c in r))==len(set(c for d,c in r))==4
    z=[(pair(d),pair(c)) for a,d,c in rows if a in axes]
    assert len(z)==12 and Counter(Counter(d for d,c in z).values())=={2:6}
    assert len(set(c for d,c in z))==12
    return len(rows)

def inputs():
    Z={int(k):v**int(k) for k,v in read('ten/radii.json')['W'].items()}
    w=read('weighted/moments.json')['costs']
    Z[2]=F('.247')**2
    Z[4]=F(w['field']['4'])
    T={int(k):F(v) for k,v in w['gradient'].items()}
    j=read('t228/checked.json')['sharp_displacement']
    T[2]=F(j['joint_budget_upper'])*max(F(k)/F(v) for k,v in j['shell_prices'].items())
    def moments(s):return {F(k):F(t['cost']) for k,t in read(s)['bounds'].items()}
    P=moments('channel/rates.json')
    Q=moments('force_cv/costs.json')
    for k in P:Z[k]=min(P[k],Z[k])
    W={}
    for e in [F('.1'),F(1)]:
        # Take the minimum of all known estimates, without a default finite cutoff.
        W[e]={}
        for k in P.keys()|Q.keys()|T.keys():
            vals=[]
            if k in T:vals.append(T[k]+e*Z[k])
            if k in P:vals.append(P[k])
            if k in Q:vals.append(Q[k]*10*e)
            W[e][k]=min(vals)
        assert W[e][14]==P[14]>1500
    return Z,W
Z,W=inputs()
def bridge(tab,r):
    if r in tab:return tab[r]
    l=max(k for k in tab if k<r)
    h=min(k for k in tab if k>r)
    return root(tab[l],(h-r)/(h-l))*root(tab[h],(r-l)/(h-l))

def displacement(side,j,k,r):
    m=j+k
    if not m:return F(1)
    b=[(k,9)] if side else [(j,18),(k,45)]
    b=[(x,t) for x,t in b if x]
    l=sum(x for x,_ in b)
    assert r>=m and r>=2
    def bound(h,v):
        s=root(bridge(Z,r),F(m)/r-h/2)*root(v,h/2)
        # Split exactly h of the l labelled nonuniform legs off to T.
        for x,t in b:
            z=h*x/l
            if z:s*=root(z/(h*t),z/2)
            if x>z:s*=root((x-z)/(m-h),(x-z)/2)
        if m>l:s*=root(F(m-l)/(m-h),F(m-l,2))
        return s
    return min([bound(F(0),F(1))]+[bound(min(F(l),2*m/r),bridge(t,r)) for t in W.values()])

@lru_cache(None)
def four(n):
    return [(i,j,k,n-i-j-k) for i in range(n+1) for j in range(n-i+1) for k in range(n-i-j+1)]
@lru_cache(None)
def moment(side,j,k,n):
    if n==0:return F(1)
    if side:
        N=(6-j)*n
        return F(f(2*N),2**N*f(N))/q0**N*(F(1,6**n) if k else
            prod(F(i+2,3)/qA for i in range(1,n+1)))
    if j+k<=1:
        count=0
        for z in four(n):
            a=f(n)//prod(f(v) for v in z)
            count+=a**(2-j-k)*prod(f((2-j)*v)*f((1-k)*v) for v in z)
        scale=16 if not j+k else 48 if j else 96
        return count*(1 if not j+k else 3)/(scale*qD**(2-j)*qC**(1-k))**n
    if j+k==3:return F(1,384**n)
    # Maximum of independent rate-q exponentials via exponential spacings.
    terms,q,div=(12,qC,96) if j==2 else (6,qD,192)
    h=[F(1)]+[F()]*n
    for t in range(1,terms+1):
        for i in range(1,n+1):
            h[i]+=h[i-1]/(q*t*div)
    return h[n]*f(n)

def gaussian(side,j,k,inv):
    if not inv:
        assert (j,k)==((6,1) if side else (2,1))
        return root(moment(side,j,k,1),F(1,2))
    u=1/(2*inv)
    i=u//1
    z=u-i
    a=root(moment(side,j,k,i),inv*(1-z))*root(moment(side,j,k,i+1),inv*z)
    if not side and j+k==1:
        a=min(a,*(root(moment(side,j,k,n),F(1,2*n)) for n in range(ceil(u),ceil(u)+4)))
    return a

def main():
    # Integrated simplex decay via complete homogeneous polynomials.
    h=[F(1)]+[F()]*6
    for i in (1,3,5):
        z=(9+i*q0)/250
        for m in range(1,7):h[m]+=z*h[m-1]
    area=sum((-1)**m*h[m]/f(m+3) for m in range(7))
    multiplier=area*F(2*35,250*9*72)
    profile=read('channel/orbit.json')
    answers={}
    for v in profile['costs']:
        p=F(v['p'])
        q=F(v['q'])
        assert p>=2 and 1/p+1/q==1
        factors=[]
        for side,rules in enumerate(v['terms']):
            assert {(j,k) for j,k,r,ref in rules}==set(product(range(7 if side else 3),range(2)))
            total=0
            for j,k,r,ref in rules:
                r=F(r)
                inv=1/(q if side else p)-F(j+k)/r
                assert inv>=0
                price=comb(6 if side else 2,j)*gaussian(side,j,k,inv)*displacement(side,j,k,r)
                assert price<=F(ref),(side,j,k,r,float(price),ref)
                total+=price
            assert total<=F(v['late' if side else 'early'])
            factors.append(total)
        price=prod(factors)*multiplier
        assert price<=F(v['cost'])
        answers[str(p)]=fmt(price)
    return dict(cubic_orbit=geometry(),profiles=answers)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
