"""Outward rational Bernstein certificate for the true steady-state weighted score."""
from pathlib import Path
from fractions import Fraction as F
from math import comb,isqrt,ceil
from itertools import product
import json,sys
home=Path(__file__).resolve().parent
case='2'if '--new'in sys.argv else ''
assert __debug__
def upper(x):
    t=ceil(x*10**15)
    return str(t//10**15)+'.'+str(t%10**15).zfill(15)
def sqrtlower(x):
    assert x>0
    s=10**32
    return F(isqrt((s*s*x.numerator)//x.denominator),s)
def mul(a,b):
    n=len(a)-1;m=len(b)-1
    out=[F()]*(m+n+1)
    for i,v in enumerate(a):
        for k,y in enumerate(b):
            out[k+i]+=F(comb(n,i)*comb(m,k),comb(m+n,i+k))*v*y
    return out
def elevate(a,n=4):return mul(a,[F(1)]*(n+2-len(a)))
def lin(*terms):
    out=[F()]*5
    for w,a in terms:
        if not isinstance(a,list):a=[a]
        for j,z in enumerate(elevate(a)):out[j]+=w*z
    return out
def shifted(a,d):
    return [v+d for v in a]
def diff(a,h):
    return [(len(a)-1)*(v-u)/h for u,v in zip(a,a[1:])]
def bern_to_taylor(a):
    n=len(a)-1
    return [comb(n,j)*sum((-1)**(j-k)*comb(j,k)*a[k] for k in range(j+1)) for j in range(n+1)]
m=F('2.974')
beta=F('.824')
e=F('.02')
Q=[9*sum(t*t for t in u) for u in product(range(-3,4),repeat=3) if sum(t*t for t in u)<=9]
assert len(Q)==123

def check(p):
    n=p['n'];R=F(p['radius']);h=2*R/n
    k,lam,b,L,z=[F(p[key]) for key in ['kappa','lam','b','L','center']]
    r=m+k
    assert r>0 and 0<lam<2 and min(b,L,R)>0
    lift=F(p['w']);sh=p['shell'];cf=F(p['coef'])
    assert lift>=0 and ((not sh and cf==0) or (sh and not lift and 0<cf<1))
    gram=json.loads((home/('gram'+case+'.json')).read_bytes())
    assert lam==F(gram['lam']) and gram['charge']==4 and F(gram['C'])==35 and lift==F(gram['w']) and z==beta and not sh and not cf
    assert F(gram['L'])==L
    coef=F(gram['C'])
    shift=trace=S=T=F()
    ratio=F(1)-F(1,10**17)
    for i in Q:
        q=m+i
        delta=4*lift*i/(q*q)+lam*cf*(i==sh)
        s=1-delta/lam
        assert s>0
        t=sqrtlower(s)
        assert delta<=lam*(1-t*t)<=delta/ratio
        trace+=delta*(1-t*q/(r+i))*(-2*e*m*i/(2*q+m))
        shift+=lam*(k-t*(r+i-t*q))/2
        S+=t/(r+i)
        T+=t*i/(r+i)
    c=F(p.get('corr',0))
    mu0=F(p.get('mu0',1))
    V0=mu0/b-c*c
    assert V0>0 and 0<mu0<=1
    h1,h2,h3=1/(b*V0),-c/V0,mu0/V0
    D=max(1/(2*r*(1-c)+q*(1-1/b-1/L)+r*r*(1-mu0)/q) for q in Q if q)
    assert D>0
    for q in Q:
        assert mu0*r*r+2*r*q*c+q*q*(1/b+1/L)+q/D<=(q+r)**2
    W=D/lam
    def terms(x):
        y=shifted(x,-beta)
        xx=mul(x,x)
        yy=mul(y,y)
        d=[(m-1)*w-m*beta-v/6 for w,v in zip(elevate(x,3),mul(x,xx))]
        dp=[m-1-t/2 for t in xx]
        t=shifted(x,-z)
        base=lin((trace-8*e*T,y),(m,mul(y,d)),(-123,dp),(lam*k*m/2+lam*k*k/4,yy),(-lam*k/2,123),(1,shift))
        slope=lin((1,lift/ratio),(1,dp),(lam*k/2,1),(e*(m+8),y),(coef*L*e*e/lam,mul(t,t)))
        return y,base,slope
    # Verify all tails in the power basis on [0,infinity).
    tails={}
    for side in (-1,1):
        _,base,slope=terms([side*R,side*(R+1)])
        ca=bern_to_taylor(base)
        cs=bern_to_taylor(slope)
        assert max(ca)<0 and max(cs)<=0 and max(cs[:3])<0
        tails[str(side)]=dict(base=list(map(str,ca)),slope=list(map(str,cs)))
    assert p['scale']>0
    A,B=[[F(v,p['scale']) for v in p[key]] for key in ['a','B']]
    assert len(A)==len(B)==2*n+1 and A[0]==A[-1]==B[0]==B[-1]==0
    bound=F()
    disc=F(1)
    where=None
    for i in range(n):
        a=A[2*i:2*i+3]
        w=B[2*i:2*i+3]
        x=[i*h-R,(i+1)*h-R]
        y,base,slope=terms(x)
        v=lin((1,slope),(-1,diff(w,h)))
        residual=lin((1,base),(-r,mul(y,a)),(r*S,diff(a,h)),(T,diff(w,h)),
                     (1/lam,[h1*s*s+2*h2*s*t+h3*t*t for s,t in zip(a,w)]))
        for j,(t,u) in enumerate(zip(v,residual)):
            f=1-4*W*t
            assert f>0
            disc=min(disc,f)
            phi=(1-sqrtlower(f))/(2*W)
            val=u+T*phi
            if val>bound:
                bound=val
                where=(i,j)
    return dict(B_upper=upper(bound),D=str(D),disc_lower=upper(disc-F(1,10**15)),
                max_cell_0based=list(where),count=n*5,tails=tails)

if __name__=='__main__':
    d=check(json.loads((home/('spline'+case+'.json')).read_bytes()))
    print(d['B_upper'])
    if '--store'in sys.argv:
        with (home/('form'+case+'.json')).open('x',encoding='ascii')as fp:json.dump(d,fp,indent=1);fp.write('\n')
    else:assert d==json.loads((home/('form'+case+'.json')).read_bytes())
