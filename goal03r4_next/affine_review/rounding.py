"""A posteriori binary64 guards for the two launch columns under explicit input/library assumptions."""
from decimal import Decimal as D, getcontext, ROUND_CEILING
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import json
ctx=getcontext()
ctx.prec=100
ctx.rounding=ROUND_CEILING
eps=D('1.2e-16')
tiny=D('1e-32')
one=D(1)

class Ball:
    # self.m >= |v|, self.e >= |v_float-v|. All inputs are nonnegative bounds.
    def __init__(self,m,e=0):
        self.m=D(m);self.e=D(e)+tiny
        self.h=self.m+self.e
    def __add__(self,x):
        y=to(x)
        return Ball(self.m+y.m,self.e+y.e+eps*(self.h+y.h))
    def __mul__(self,x):
        y=to(x)
        return Ball(self.m*y.m,self.e*y.h+self.m*y.e+eps*self.h*y.h)
    __rmul__=__mul__
    __radd__=__add__
    def __truediv__(self,v):return Ball(self.m/v,(self.e+eps*self.h)/v)
    def div(self,q,qlo):
        assert q.e<D('1e-11')
        inv=D('1.00000000002')/qlo
        return Ball(self.m/qlo,(self.e+self.m*q.e/qlo+eps*self.h)*inv)
def to(a):return a if isinstance(a,Ball) else Ball(a)
def root(x):return x.sqrt().next_plus()
def cost(lo,rho,left,tau):
    low=lo*lo+left*left;high=rho*rho+tau*tau
    if low>128:return (D(0),)*3
    T=min(high,max(D('3.6'),low))
    # Exact dyadic inputs to 7.2*T-T*T.
    R=D(3072)/(D(3072)-D('7.2')*T+T*T)
    for _ in range(6):R=R*R
    qlo=1+lo*lo/2
    rr=rho*rho;cc=rho*rr
    t=Ball(tau,D('2e-15')*tau)
    r=Ball(rr,D('3e-14')*rr)
    s=Ball(12*cc,D('1.2e-12')*cc)
    y=Ball(125*rr*rr,D('2.5e-11')*rr*rr)
    u=Ball(D('2.5')*cc,D('3e-13')*cc)
    d=Ball(D('.00436')*rr,D('1e-14')*rr)
    l=Ball(D('.03133')*rr,D('1e-14')*rr)
    a,L,z,d0=[Ball(v,'5e-15') for v in ['.008755','.16801','.03138','.000768']]
    offset=Ball('.0063','3e-14')
    L=l+L
    q=1+Ball('.5')*r
    f=u+t*(L+a*t*t)
    b1=((Ball('.5')+z*Ball('.25'))*L*L+d0).div(q,qlo)
    b=(L*u+s*b1/6).div(q,qlo)+b1*t
    G=q*t+s/6+t*t*t/6
    wt=Ball('.3','1e-16')*(t*t+r)+(y+4*t*s+6*r*t*t+t*t*t*t)/24
    # Unweighted crude output guard for underflow and overflow checks.
    def residual(v):
        e=Ball('.5')*(v*v+z)+(v*v*v*v+6*z*v*v+3*z*z)/24+d+offset+d0*t*t
        return e+G*b+b1
    assert residual(f).h<D('1e40') and b.h<D('1e40')
    # Evaluate the error that is subsequently multiplied by R. Each term
    # has nonnegative coefficients and contains at most four powers of |f|.
    C=80*(D('.056')+D('.031')*G.h+R*(b1.h+d.h+D('.03')+D('.001')*tau*tau))
    v=Ball(min(f.m,root(root(C/R))+f.e),f.e)
    ref=residual(v)
    def protect(delta,bnd):
        val=R*delta
        return val*(2*bnd+val)+(2*wt.e+D('1e-13'))*bnd*bnd+tiny
    return protect(ref.e,D('.056')),protect(b.e,D('.031')),wt.e
def run():
    assert __debug__
    p=Path(__file__).resolve().parents[1]/'tangent'/'affine.jsonl'
    rows=[json.loads(r) for r in p.read_text().splitlines()]
    assert len(rows)==512 and all(max(r['peak'][j] for r in rows)<cap for j,cap in enumerate([.003006,.000909]))
    stack=[(D(0),D(12),D(0),D(12),0)]
    peak=[D(0)]*3
    count=0;depth=0
    while stack:
        a,b,c,d,n=stack.pop()
        x=cost(a,b,c,d)
        if max(x[:2])<D('9e-10') and x[2]<D('1e-6'):
            peak=list(map(max,peak,x));count+=1;depth=max(depth,n)
        else:
            assert n<8,(a,b,c,d,x)
            mid=(a+b)/2;ctr=(c+d)/2
            for i,j in [(a,mid),(mid,b)]:
                for g,h in [(c,ctr),(ctr,d)]:stack.append((i,j,g,h,n+1))
    print('accepted boxes, depth, two guarded errors and log-weight absolute error',count,depth,*map(float,peak))
    # E exp(.75*T) from the 123 real modes. No new sample or test.
    from coeff import K,names
    m=F(1)
    for i in names:
        q=K[i]+F('1.6')
        m*=q/(q-F('1.5'))
    a=sum(F(96)**k/factorial(k) for k in range(240))
    prob2=2**50*m/(a*a)
    assert prob2<F('1e-30')**2
    print('T>128 union allowance',float(prob2)**.5)
if __name__=='__main__':run()
