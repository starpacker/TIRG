"""Two ordered split integrations at fixed x=r/h, grouped by the actual history.
Integer rates are in units 1/250000. Exact weights refer to dx and J, not -J.
No global time shift of a group after capping the legs."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial
from functools import lru_cache
import json
assert __debug__
h=F(1,250)
mass=2974
q=tuple(mass+k for k in (9000,45000,18000,18000))
rate_unit=250000
omega=2*mass
gamma=F(omega,rate_unit)
scale=10**60

def words():
    # Times in the order (a,c,d,d). Both mean and increments are expanded.
    out=Counter()
    for u,v,base in [(1,1,6),(1,2,-8),(1,3,2),(2,2,1)]:
        for s,t in ((u,v),(v,u)):
            for j in range(s,5-t):
                fee=F(base,2*u*v*(5-u-v)*6)
                for left,wl in [(j,1),(j-s,-1)]:
                    for right,wr in [(j+t,1),(j,-1)]:
                        for a,d,sign in [(left,right,1),(right,left,-1)]:
                            for b,wb in [(j-s,1),(j,4),(j+t,1)]:
                                k=min(a,j,d,b)
                                w=(a-k,j-k,min(d,b)-k,max(d,b)-k)
                                out[w]+=fee*wl*wr*wb*sign
    z={k:x for k,x in sorted(out.items()) if x}
    assert len(z)==60 and sum(map(abs,z.values()))==F(475,12)
    assert z[3,0,0,0]==-F(2,9)
    for t,v in z.items():
        s=tuple(max(t)-k for k in t)
        assert z[s[0],s[1],s[3],s[2]]==-v
    return z

def history(w,j):
    return tuple(i if i<=j else -1 for i in w)

def pairs(w,j):
    """Sum a word as rates c exp[-(a+b*y)/250000], y=j+1-x."""
    assert 0<=j<max(w)
    n=[sum(t>i for t in w) for i in range(max(w))]
    def integral(i):
        # Integral of exp(-omega*(v-x)/250000) dv in cell i, omit 1/gamma.
        return [(0,0,1),(0,1,-1)] if i==j else [(i-j-1,1,1),(i-j,1,-1)]
    base=sum(v*(t-j-1) for v,t in zip(q,w) if t>j)
    drift=sum(v for v,t in zip(q,w) if t>j)
    terms=Counter()
    for i in range(j,len(n)):
        # Upper time, followed by intermediate time, then the cut at x.
        for k in range(j,i+1):
            c=F(-3*n[i],6)*F(-3*n[k]-2,6)*F(-3*n[j]-4,6)
            if i==k:c/=2
            for (l,z,p),(r,t,s) in product(integral(i),integral(k)):
                terms[base+omega*(l+r),drift+omega*(z+t)]+=p*s*c*h/gamma**2
    return {k:v for k,v in terms.items() if v}

def collect():
    words0=words()
    out=defaultdict(Counter)
    for w,k in words0.items():
        for j in range(max(w)):
            for rates,c in pairs(w,j).items():
                out[j,history(w,j)][rates]+=k*c
    return {a:{k:v for k,v in sorted(d.items()) if v} for a,d in sorted(out.items())}

@lru_cache(None)
def expbounds(A):
    z=F(A,rate_unit)
    assert 0<=z<=2
    # Horner form of the odd and the even Taylor polynomial.
    v=F(1)
    for k in range(51,0,-1):v=1-z*v/k
    return F(v*scale//1,scale),F(-(-(v+z**51/factorial(51))*scale//1),scale)

def integ(terms,y0,y1=None):
    # y0 single point, or interval [y0,y1].
    l=u=F()
    for (a,b),C in terms.items():
        x,z=expbounds(a+b*y0)
        if y1 is not None:
            r,s=expbounds(a+b*y1)
            x=(x-s)*rate_unit/b
            z=(z-r)*rate_unit/b
        l+=min(x*C,z*C)
        u+=max(x*C,z*C)
    return l,u

def fmt(x,up=False):
    unit=10**34
    a=-(-x*unit//1) if up else x*unit//1
    return ('-' if a<0 else '')+str(abs(a)//unit)+'.'+str(abs(a)%unit).zfill(34)
def shown(x):return [fmt(x[0]),fmt(x[1],True)]
def point(terms,j,x):
    assert j<x<j+1
    return integ(terms,j+1-x)

def report():
    terms=collect()
    original=words()
    points=(F(1,4),F(1,2),F(3,4))
    data=[]
    for (j,key),poly in terms.items():
        assert poly
        ws=[(w,str(v)) for w,v in original.items() if max(w)>j and history(w,j)==key]
        data.append(dict(cell=j,history=key,words=ws,
                        exponents=[[a,b,str(v)] for (a,b),v in poly.items()],
                        sampled=[shown(point(poly,j,j+x)) for x in points],
                        signed_integral=shown(integ(poly,0,1))))
    return dict(scope='J against dx, already divided by h^2. Terms C exp(-(a+b*(j+1-x))/250000)',
                order='a,c,-b,-b. -1 means the cut time. Old integer indices stay unchanged.',
                h=str(h),m_milli=mass,points=[str(x) for x in points],word_count=len(original),
                word_cells=sum(map(max,original)),group_count=len(data),groups=data)

if __name__=='__main__':print(json.dumps(report(),indent=1))
