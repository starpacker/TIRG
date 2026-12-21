"""Independent spectral and rational tangent checks for the freely shifted midpoint."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product
from functools import cache
from math import ceil
from runpy import run_path
import json,sys
here=Path(__file__).resolve().parent
root=here.parent
sys.path[:0]=[str(root/'tilted_hs'),str(root/'tilted_noise')]
import hs
import price_zero as zero
assert __debug__
def load(n):return json.loads((root/(n+'.json')).read_bytes())
def ceiling(x,n=50):
    return F(ceil(x*10**n),10**n)
def rad(x,p=2):
    # Bisection on positive integers, independently of sweep's floating guesses.
    assert x>=0
    if not x:return F()
    unit=10**36
    value=ceil(x*unit**p)
    a,b=0,1<<((value.bit_length()+p-1)//p)
    while b-a>1:
        z=(b+a)//2
        if z**p>=value:b=z
        else:a=z
    assert a**p<value<=b**p
    return F(b,unit)

R=F('0.00141911')
assert F(load('stein/form')['mean_error_upper'])<=R
one=load('stein_diss/single')
sign=load('stein/signed')['bounds']
op=load('stein_op/checked')['order']
previous=load('tilted/checked')
weights=(6138,6057,6234,7068,8351,9586,10373,15686,20454)
def K(i):return 9*sum(a*a for a in i)
def weight(i):
    # Average the six unoriented pairs (x+y,x-y,x+z,x-z,y+z,y-z).
    return F(sum(weights[abs(a+b)]+weights[abs(a-b)] for a,b in combinations(i,2)),60000)
ball=[i for i in product(range(-3,4),repeat=3) if K(i)<=81]
summed={tuple(a+b for a,b in zip(i,j)) for i,j in product(ball,repeat=2)}
assert len(ball)==123 and max(weight(i) for i in summed)<=F(19999,20000)
assert weight((0,0,0))==F('.6138')
@cache
def gamma(r):
    assert r>=1
    values={i:weight(i)/K(i)/(r-weight(i)) for i in ball if K(i)}
    g=max(values.values())
    for i in summed:
        v=weight(i)/r
        assert 0<v<1
        if i in values:
            # Determinant after adjoining gamma*K |tW_i|^2 to the completed square.
            assert (1-v)*(g*K(i)-v)-v*v>=0
    return g

def exp_lower(x):
    y=F(1)
    for j in range(239,0,-1):y=1+y*x/j
    return y
@cache
def event(T,u):
    rates=sorted(K(i)*(K(i)+F('2.974'))/2 for i in ball if i>tuple(-x for x in i))
    assert len(rates)==61 and 0<u<rates[0] and rates.count(rates[0])==3
    rate=rates[0]
    markov=1/exp_lower(u*T)
    for a in rates:markov*=a/(a-u)
    # Tilted moments of V,V² computed one exponential at a time.
    A,B,D=F(1),F(),F()
    for a in rates[3:]:
        d=a-rate
        A,B,D=a*A/d,a*(B+A/d)/d,a*(D+2*B/d+2*A/d**2)/d
    h=1+rate*T
    survival=(A*(1+h*h)/2-B*rate*h+D*rate**2/2)/exp_lower(rate*T)
    return ceiling(min(markov,survival))

@cache
def inputs(j):
    # Independent decoding of the frozen 6-by-3 proposal table.
    T,u,b,L,r=[
        (600,48,150,8,10),(500,47,170,10,10),(600,48,230,11,10),
        (800,50,260,12,10),(600,48,150,12,13),(600,48,105,10,10)
    ][j//3]
    rho=F((0,25,85)[j%3],1000)
    T,beta,r=F(T,1000),F(b,1000),F(r,10)
    # Reciprocal of the three-term Cauchy denominator.
    a0=F(1,2)
    a1=F(1,6)+4*rho
    a2=beta/T
    c=a0*a1*a2/(a0*a1+a0*a2+a1*a2)
    loss=27*F(1227,40)*F(1,50)**2*r
    alpha=1-loss-beta-2*gamma(r)*c*c*L
    assert 0<c<1 and alpha>0
    return alpha,c,L,event(T,u),rho

@cache
def raw(p,j):
    alpha,c,L,bad,rho=inputs(j)
    z=zero.prices(c,L)[p]
    D=rad(z['joint_main']**p+zero.bad(p,bad),p)
    transverse=F(one[str(p)]['column_offdiag'])/F('1.439')
    col=min(F(one[str(p)]['zero']),rad(D**2+transverse**2/F('.9')))
    o=min(F(sign[str(p)]['op']),F(op[str(p)]['op']))
    assert col<=o
    H=hs.bound2(p,c,L,bad)
    return H,col,o,transverse
@cache
def costs(p,j,t):
    H,d,o,e=raw(p,j)
    y=rad((1/(1+9*t))**(p-2),p)
    assert 0<y<=1
    # Traces by the characteristic polynomial, no repeated 2-by-2 product.
    trace=d*d+y*o*o
    det=y*(d*d*o*o-e*e*(d+o)**2)
    x,z=F(2),trace
    for i in range(2,p//2+1):
        x,z=z,trace*z-det*x
    return H*H,(p-2)*min(rad(z,p//2),y*o*o+(1-y)*d*d,o*o)

def verify(p,anchor,row):
    j,l,k,u=anchor
    assert row[:3]==[j,l,k] and 0<=j<18
    t,x,z=F(l,10),F(k,10**10),F(u,10**10)
    assert t>=0 and x>0 and z>=0
    alpha,c,L,_,rho=inputs(j)
    a,b=costs(p,j,t)
    h=F(2,p)
    A0=x**p
    J0=z*A0
    # Bound three positive concave terms by their affine tangents directly
    # at A=S=x^p, J=z*x^p. The quartic borrowing uses only the prior table.
    debit=F()
    if rho:
        assert p<14
        debit=rho*min(F(r[3]) for r in previous[str(p+2)]['rows'])
    A,B,S,C=F(1),alpha,F(),debit
    for factor,shift in [(a,c*L/9),(b,t)]:
        base=A0+J0*shift
        val=factor*rad(base**(p-2),p)
        slope=(1-h)*val/base
        A-=slope
        B-=shift*slope
        C+=h*val
    S-=F(p-1,p)*R/x
    C+=R*x**(p-1)/p
    assert A>0 and B>0 and A+S>0 and C>0
    X,Y=map(F,row[3:])
    assert X*(A+S)>=C and Y*B>=C
    return bool(rho)

def run():
    gram=run_path(str(root/'burn_stein/audit.py'))['run']()
    assert gram['residual']==0
    anchors=load('free_mean/params')
    data=load('free_mean/checked')
    assert set(anchors)==set(data)==set(map(str,range(4,16,2)))
    count=debits=0
    for s,d in data.items():
        p=int(s)
        for a,row in zip(anchors[s],d['rows'],strict=True):
            debits+=verify(p,a,row)
            count+=1
        for key,n in [('s',3),('J',4)]:
            best=min(d['rows'],key=lambda r:F(r[n]))
            val=d['summary'][key]
            assert val['j']==best[0] and F(val['after'])**p>=F(best[n])
            assert F(val['before'])**p>=min(F(r[n]) for r in previous[s]['rows'])
    return dict(supports=count,borrowed=debits,orders=len(data),real_gram=gram,
                frequencies=len(summed),gamma={str(r):str(gamma(r)) for r in (F(1),F('1.3'))})
if __name__=='__main__':print(json.dumps(run(),indent=1))
