"""Static angular prices. Only the two certified input tables are loaded."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil,isqrt,prod,log,expm1
from functools import cache
import json
here=Path(__file__).resolve().parent
inputs=json.loads((here.parent/'burn_stein/transfer.json').read_text())
planes=json.loads((here/'supports.json').read_text())
assert __debug__
unit=10**25
def rounded(x):return F(ceil(x*unit),unit)

@cache
def power(x,a):
    x,a=F(x),F(a)
    assert min(x,a)>=0
    if not a:return F(1)
    if not x:return F()
    if a.denominator==1:return x**a.numerator
    # Exponent in the adverse direction on a binary grid. Each product and square root rounds up.
    depth=53
    n=2**depth
    exp=ceil(a*n) if x>1 else (a*n)//1
    k,r=divmod(exp,n)
    acc=ceil(unit*x**k)
    v=ceil(unit*x)
    for i in reversed(range(depth)):
        v=1+isqrt(unit*v-1)
        if (r>>i)&1:acc=(acc*v+unit-1)//unit
    return F(acc,unit)

@cache
def monomials(p):
    src=inputs[str(p)]
    Q={(F(),F()):F(src['s'])**p}
    for j,row in src['steps'].items():
        Q[F(j),F()]=F(row['moment'])
        Q[F(j),F(1)]=F(row['gradient'])
    for i in range(25):
        u=F(i,24)
        m=min(power((1-u)*F(A),1-u)*power(u*F(B),u)
              for _,_,_,A,B in planes[str(p)])
        Q[u,u]=min(Q.get((u,u),m),m)
    return tuple((a,b,log(float(c)),c) for (a,b),c in Q.items())

@cache
def hull(p,g,right):
    M=monomials(p)
    level=log(9 if right else 81)
    pts=[]
    for i,(a,b,z,_) in enumerate(M):
        if b==g or (b>g)==right:pts.append((a,z+(float(g-b))*level,((i,F(1)),)))
        if b>=g:continue
        for j,(c,d,w,_) in enumerate(M):
            if d<=g:continue
            t=(g-b)/(d-b)
            pts.append((a+(c-a)*t,z+float(t)*(w-z),((i,1-t),(j,t))))
    chain=[]
    for row in sorted(pts):
        x,z,_=row
        if chain and x==chain[-1][0]:continue
        while len(chain)>=2:
            a,q,_=chain[-2]
            b,r,_=chain[-1]
            if (r-q)*float(x-b)<(z-r)*float(b-a):break
            chain.pop()
        chain.append(row)
    return chain

@cache
def choose(p,alpha,beta,gamma):
    g=min(gamma,F(1))
    best=None
    def trial(x,price,legs):
        nonlocal best
        if x>beta:return
        a,b=float(alpha),float(beta-x)
        if a and b:price+=a*log(a/(a+b))+b*log(b/(a+b))
        if best is None or price<best[0]:best=price,legs
    for side in (False,True):
        G=hull(p,g,side)
        for node in G:trial(*node)
        for (x,c,left),(y,d,right) in zip(G,G[1:]):
            if x>=beta:continue
            t=min(F(1),(beta-x)/(y-x))
            if d<c and alpha:
                slope=(c-d)/float(y-x)
                u=float(beta)-(float(alpha)/expm1(slope) if slope<700 else 0.)
                t=min(t,max(F(),F(round(1e6*(u-float(x))/float(y-x)),10**6)))
            trial(x+(y-x)*t,c+(d-c)*float(t),tuple((i,w*(1-t)) for i,w in left)+tuple((i,w*t) for i,w in right))
    return tuple((i,w) for i,w in best[1] if w)

@cache
def angle(p,q,A,B,H):
    # (E s^p (1-x)^(A/(2q)) x^(B/(2q)) v^(H/(2q)))^q
    p,q,A,B,H=map(F,(p,q,A,B,H))
    assert p.denominator==1 and str(p) in inputs and q>0 and min(A,B,H)>=0
    alpha,beta,gamma=A/(2*q),B/(2*q),H/(2*q)
    legs=choose(p,alpha,beta,gamma)
    assert all(w>=0 for _,w in legs) and sum(w for _,w in legs)==1
    M=monomials(p)
    b=beta-sum(w*M[i][0] for i,w in legs)
    g=gamma-sum(w*M[i][1] for i,w in legs)
    assert b>=0
    val=prod(power(M[i][3],q*w) for i,w in legs)
    if alpha and b:val*=power(alpha/(alpha+b),alpha*q)*power(b/(alpha+b),b*q)
    if g>=0:val*=power(81,g*q)
    else:val*=power(F(1,9),-g*q)
    return rounded(val)

@cache
def mixed(p,a,b,c,zero=0):
    # E s^a w^b T^c |W_0|^zero with arbitrary nonnegative exponents summing to degree <= p.
    a,b,c,zero=map(F,(a,b,c,zero))
    assert min(a,b,c,zero)>=0
    q=(a+b+2*c+zero)/p
    assert q<=1
    if not q:return F(1)
    # This API returns a norm of order 1/q, hence also an expectation bound.
    return angle(p,q,zero,b+2*c,2*c)

@cache
def displacement(A,B,R,theta):
    return mixed(R,0,F(B)-theta,F(theta)/2,A)

@cache
def curl_angle(a,b,m,r):
    return rounded(power(F('6.8832'),F(m,2))*displacement(a,b+m,r,m))

@cache
def slot_angle(a,b,u,r):
    assert len(u)==3
    m=sum(u)
    if not m:return displacement(a,b,r,0)
    x=F(a+b+m,r)
    v=prod(power(F(l,m),F(l,2)) for l in u)
    def price(t):
        p=prod(power(F(1,k),F(l,2*m)*t) for k,l in zip((9,18,45),u))
        return p*displacement(a,b+m,r,t)
    return rounded(v*min(price(t) for t in (0,min(m,2*x),m)))
