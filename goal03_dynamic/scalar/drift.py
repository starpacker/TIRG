"""Y0 stationary scalar identity, independently priced at even orders."""
from fractions import Fraction as F
from math import factorial,comb,prod
from itertools import product
from functools import lru_cache
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.scalar.check import up,rt,out,ceilq,gauss,rad,gr,displacement,direct
beta=F('.824')
K={i:9*sum(j*j for j in i) for i in product(range(-3,4),repeat=3) if 0<sum(j*j for j in i)<=9}
sigma={i:1/(v+F('2.974')) for i,v in K.items()}
b={i:beta/2-F('.02')*v for i,v in K.items()}
V=sum(sigma.values())
A=1+beta**2/2+V/2
C=beta+beta**3/6+sum(b[i]*sigma[i] for i in K)
M=U=peak=0
for i in K:
    n=0
    for j in K:
        k=tuple(-x-y for x,y in zip(i,j))
        if k in K:
            n+=1
            M+=6*sigma[i]*sigma[j]*sigma[k]
            U+=2*sigma[i]*sigma[j]
    peak=max(peak,n)
wick={'N':(2,2*sum(x*x for x in sigma.values())),
      'A':(2,2*sum((b[i]*sigma[i])**2 for i in K)),
      'M3':(3,M),'Z2':(2,U)}
radial={'Z':list(sigma.values()),'bZ':[b[i]**2*sigma[i] for i in K]}
def dbl(m):
    return prod(range(1,m,2))
@lru_cache(None)
def norm(k,r):
    assert r%2==0
    if k in radial:
        if not r:return F(1)
        # cumulant recurrence for the squared weighted Gaussian norm
        n=r//2
        return ceilq(sum(comb(n-1,j-1)*2**(j-1)*factorial(j-1)*
            sum(x**j for x in radial[k])*norm(k,r-2*j) for j in range(1,n+1)))
    if k=='Z4':
        if r==2:return rt(3)*V
        return ceilq(dbl(r)*V**(r//2))
    d,e=wick[k]
    count=sum((-(3 if d==3 else 1))**i*comb(r,i)*dbl(d*r-2*i) for i in range(r+1))
    return ceilq(count*(e/factorial(d))**(r//2))
@lru_cache(None)
def normL(k,inv):
    if not k:return F(1)
    assert inv>0
    if inv>=F(1,2):return rt(norm(k,2))
    hi=2
    while inv*hi<1:hi+=2
    return ceilq(up(norm(k,hi-2),(hi*inv-1)/2)*up(norm(k,hi),(1-(hi-2)*inv)/2))
@lru_cache(None)
def mixed(i,j,r):
    m=i+j
    if not j:return displacement((i,0,0,0),r)
    ans=[]
    for a in (F(0),min(F(j),F(2*m,r))):
        X=up(F(1,9),a/2)*up(gr(r),a/2)*up(rad(r),F(m,r)-a/2)
        if m>a:
            X*=up(F(i)/(m-a),F(i,2))*up((j-a)/(m-a),(j-a)/2)
        ans.append(X)
    return ceilq(min(ans))
@lru_cache(None)
def loss(n,k,j):
    # E Y^n times an at most degree j monomial in nonzero displacement.
    result=F()
    for i in range(n+1):
        m=i+j
        if not m:continue
        choices=[]
        for r in range(max(m,2),15):
            h=1-F(m,r)
            if (k or i<n) and not h:continue
            if h and h<F(1,18):continue
            choices.append(gauss((n-i,0,0,0),h)*normL(k,h)*mixed(i,j,r))
        result+=comb(n,i)*min(choices)
    return ceilq(result)
def supremum(p,L):
    # upper coefficients on [j/32,(j+1)/32], and check the infinite ray
    poly={p:1-L/6,p-1:L*beta/2,p-2:-L*A,p-3:L*abs(C),p-4:L*(p-3)}
    top=F(0)
    for j in range(32*32+1):
        shift=[sum(v*comb(k,i)*F(j,32)**(k-i) for k,v in poly.items() if k>=i)
               for i in range(p+1)]
        if j==32*32:assert max(shift[1:])<=0
        top=max(top,shift[0]+sum(max(F(0),x)/32**i for i,x in enumerate(shift) if i))
    return ceilq(top)
def calc(p):
    k=p-3
    prices=[loss(k+1,'N',0)/2,loss(k+1,'Z',1),loss(k,'A',0),2*loss(k,'bZ',1),
        max(map(abs,b.values()))*loss(k,'',2),loss(k,'M3',0)/6,loss(k,'Z2',1)/2,
        up(122,F(1,4))*loss(k,'Z4',2)/2,rt(peak)*loss(k,'',3)/6]
    L=F('6.65')
    top=supremum(p,L)
    value=top+L*sum(prices)
    base=direct((1,0,0,0),F(p))
    return dict(transport=out(base),envelope=out(top),costs=list(map(out,prices)),
        stationary_moment=out(value),stationary_norm=out(rt(value,p)),best_norm=out(min(rt(value,p),base)))
if __name__=='__main__':
    assert __debug__
    print(json.dumps(dict(inputs=dict(V=out(V),A=out(A),C=out(C),peak=peak,
          wick_variance={k:out(e) for k,(d,e) in wick.items()}),
          orders={p:calc(p) for p in (8,10,12,14)}),indent=1))
