"""Only the 16 photographed steps use the odd martingale occupation price."""
from pathlib import Path
import sys,math
from fractions import Fraction as F
from functools import lru_cache
from power_mid import inputs,fourth
from mpmath import iv
R=iv.mpf
sq=iv.sqrt
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'clock'))
from calendar_bound import grid
sys.path.insert(0,str(base/'weakdual/spectrum'))
from thermal import n48
iv.dps=43
def rr(a):return R(a.numerator)/a.denominator
def hyper(t):
    x,y=iv.exp(2*t),iv.exp(-2*t)
    return (x+y)/2,(x-y)/2
@lru_cache(None)
def prices():
    # t=(64/16)-scaled single time. We use the lower end of each convex segment.
    rows=[(x/4,y/F(4)) for x,_,y,_,_ in grid if x<F('.9')]
    assert len(rows)>100 and all(a<b and c>d>=0 for (a,c),(b,d) in zip(rows,rows[1:]))
    x,u,y,q,_=next(r for r in grid if r[0]<F('.9')<=r[1])
    rows.append((F('.225'),(y+(q-y)*(F('.9')-x)/(u-x))/4))
    costs=[]
    # fourth moment of exp(-t)(sinh(B)+u*cosh(B)). All constants are upper bounds.
    m,n=R('.042764'),R('.007452')
    for (x,q),(y,v) in zip(rows,rows[1:]):
        a=rr(y)
        k=iv.exp(12*a)
        h=iv.exp(-4*a)
        m4=((k-4+3*h)+6*m*(k-h)+n*(k+4+3*h))/8
        costs.append(sq(rr(y-x)*m4*rr(q-v)))
    # Tangent slopes sqrt(dt*m4/(4*mass)) are increasing. Verify via the hull
    # slopes and monotonicity of all three fourth-moment contributions.
    for (a,b),(c,d),(e,f) in zip(rows,rows[1:],rows[2:]):
        assert (b-d)*(e-c)>=(d-f)*(c-a)
    costs[-1]+=costs[-1]*rr(rows[-1][1]/(2*(rows[-2][1]-rows[-1][1])))
    return rows,costs

def band(start,t,e,o):
    # Integrated mean square tail of E0*sinh and O0*cosh errors.
    x,y=hyper(t)
    a,b=hyper(start)
    return ((x-a)*e**2+(y-b)*o**2)/2
def deviation(N,verbose=True):
    # w48 = F+d. Only its centered even part is used.
    m2,m4,m6=map(R,('.042764','.007452','.004655'))
    z=R('.03138')
    a0=sq(m4/4+m6/24+R('.00587')/576)+R('.001375')
    b0=sq(m6/36+z*z*m2/4)
    a=a0+N
    b=sq(m2)+b0+N
    rows,cost=prices()
    tail=R(0)
    best=R(1)
    for (j,(x,_)),v in reversed(list(zip(enumerate(rows),cost))):
        tail+=v
        t=rr(x)
        c,s=hyper(t)
        central=c*(1+a*a)+s*b*b-1
        k=band(t,R('.225'),a,b0+N)
        cand=central+2*(sq(tail)+sq(k))**2
        if cand.b<best:
            best=cand.b
            tab=(j,x,central,tail,k)
    if verbose:print('N, initial e deviation, o, split, central, ordinary tail integral, error integral',
                     float(N),float(a.b),float(b.b),float(tab[1]),*map(lambda w:float(w.b),tab[2:]))
    return a.b,sq(best).b

def price(even,odd,verbose=True):
    N=n48(even,odd,verbose=False)
    q,r=deviation(N,verbose)
    p=inputs()
    a=p['a']
    b=fourth(R('.958'),p)
    assert b>(1+r*r)*a*a
    P=a+r*sq(b-a*a)
    nu=R('.000748')
    noise=2*nu*(2*p['high']+(q+r)*sq(p['high']/30))+2*nu**2
    transfer=R('2.36')**2*R('3.26155e-8')
    total=(P+noise+transfer).b
    if verbose:print('final even weight, P, readout, K-H, second bound',*map(lambda x:float(x.b),(r,P,noise,transfer)),total)
    return min(total,R('.006742437').b)
if __name__=='__main__':
    assert len(sys.argv)==3
    print('conditional only, given T4 RMS',sys.argv[1:])
    price(*sys.argv[1:])
