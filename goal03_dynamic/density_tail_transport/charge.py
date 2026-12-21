"""Signed time exchange and the exact Gaussian posterior call. Rational dual auditor."""
from fractions import Fraction as F
from math import atanh,ceil,erfc,factorial,isqrt,sqrt
from functools import lru_cache
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
def load(p):return json.loads((here.parent/p).read_bytes())
def atan_pair(x,n=115):
    upper=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(n+1))
    assert n%2==1
    return upper,upper+x**(2*n+3)/(2*n+3)
def at(x,n=150):
    assert 0<=x<1
    a=sum(x**(2*j+1)/(2*j+1)for j in range(n))
    return a,a+x**(2*n+1)/((2*n+1)*(1-x*x))
def up(x,z=10**26):
    k=isqrt(int(x*z*z))
    return F(k+(k*k<x*z*z),z)
def display(x,upper=True):
    z=10**23;p=ceil(x*z)if upper else x*z//1
    return ('-'if p<0 else '')+f'{abs(p)//z}.{abs(p)%z:023d}'
def check_js(r,J,p,q):
    a,b=at(r)
    y,z=at(p)
    # phi(0)=phi'(0)=0. phi'' flips from positive to negative, back to positive.
    turn=1/(J*(1-r))-1
    assert 0<1-1/J<r*r and r<turn<p<q<1
    lo=4*J*(p*y-at(p*p/(2-p*p))[1])+2*((1-r*p)*(y-b)-p+r)/(1-r)-2*p*z
    def slope(x):
        y,z=at(x)
        t=2*((1-r*x)/(1-x*x)-1)/(1-r)-2*x/(1-x*x)
        return 4*J*y+t-2*r*(z-a)/(1-r)-2*z,4*J*z+t-2*r*(y-b)/(1-r)-2*y
    assert slope(p)[1]<0<slope(q)[0]
    gap=lo+(q-p)*slope(p)[0]
    assert gap>0
    return display(gap,False)
Q=10**58
a0,a1=atan_pair(F(1,2));b0,b1=atan_pair(F(1,3))
pl,pu=4*a0+4*b0,4*a1+4*b1
M=up(1/(2*pl),Q)
assert F(".3989")<M<F(".3990") and M-2*F(1,Q)>0 and (M-2*F(1,Q))**2*2*pu<=1
eps=F(1,10**32)
N=240
assert F(32)**N/factorial(N)<F(1,Q)
def bell(x):
    # Phi, density; inputs approximating normal arguments to <=2e-48.
    assert x*x<=64
    w=x*x/2
    t=Q;gauss=0;integral=0
    for i in range(N):
        gauss+=t
        integral+=t//(2*i+1)
        t=(-t*w.numerator)//(w.denominator*(i+1))
    return F(1,2)+M*x*F(integral,Q),M*F(gauss,Q)
@lru_cache(None)
def logit(r):
    lo,hi=at(r);y=F(lo*10**51//1,10**51)
    assert y<=lo and hi-y<F(2,10**51)
    return y
def heat(r,t):
    # v=125*t^2. Derivative K, intercept H; fee=v*K-H.
    if not t:return F()
    assert F(1,20)<=t<=5 and 0<r<=F(9,20)
    v=125*t*t
    a=logit(r)
    b,d=bell(t-a/t)
    l,_=bell(-t-a/t)
    u=((1+r)/(1-r))*l
    k=b-u
    fee=v*k-125*(k+a*(b+u)-2*t*d)
    assert -eps<=fee<=v+eps
    return fee+eps
def trial(r,s):
    # Proposal only. The auditor accepts any t in range.
    if not s:return F()
    y=atanh(float(r));p=(1+float(r))/(1-float(r));a=.05;b=5.
    for _ in range(48):
        t=(a+b)/2
        d=.5*(erfc((y/t-t)/sqrt(2))-p*erfc((y/t+t)/sqrt(2)))
        if d<float(s):a=t
        else:b=t
    return F(round(5*10**10*(a+b)),10**11)
def dual(s,m,lam,e,k):
    if not s:return F()
    h=s*lam/(lam-s)
    a=1e-9;b=10.
    for _ in range(45):
        r=sqrt(a*b)
        w=sqrt(float(h/(3*e))*(1+r))
        y=sqrt(float(h/(2*k))*(1+1/r))
        if y>r*sqrt(float(m)+w):a=r
        else:b=r
    t=F(max(1,round(5*10**10*(a+b))),10**11)
    p=h*(1+t);q=h*(1+1/t)
    return p*m+2*p*up(p/(3*e))/3+q*q/(4*k)
def certify(r,J,p,q,lam,e,k,C):
    assert lam>1 and min(e,k,C)>0
    gap=check_js(r,J,p,q)
    m=F(load('density_prefix/flux.json')['mean'])
    @lru_cache(None)
    def A(s):return dual(s,m,lam,e,k)
    n=0;dep=0;floor=F(1);intervals=[]
    def visit(a,b,d):
        nonlocal n,dep,floor
        t=trial(r,(a+b)/2)
        v=125*t*t
        slack=C-heat(r,t)+min(a*v-A(a),b*v-A(b))
        if slack>0:
            intervals.append([str(a),str(b),str(t)])
            floor=min(floor,slack);n+=1;dep=max(dep,d)
            return
        assert d<40,(float(a),float(b),float(slack))
        mid=(a+b)/2
        visit(a,mid,d+1);visit(mid,b,d+1)
    visit(F(0),F(1),0)
    inp=load('density_hodge_product/movie.json')
    noise=F(load('density_hodge_product/checked.json')['Q'])
    P4=F(load('density_hodge_second/checked.json')['P']['mu4'])
    W3=F(load('density_prefix_joint/moments.json')['U']['third'])
    fees=dict(A=lam*noise**2,P=k*P4,U=e*W3,constant=C)
    cost=sum(fees.values());R={};T=F('.016')
    for c,bill in inp['fees'].items():
        v=F(bill['four_JS_rate'])
        R[c]=dict(R=display(v),JS_part=display(J*v*T),KL=display(T*(J*v+cost)))
    return dict(r=str(r),J=display(J),js_gap=gap,subintervals=n,max_depth=dep,dual_slack=display(floor,False),
                fees={i:display(w)for i,w in fees.items()},tail_rate=display(cost),camera=R,intervals=intervals)
cases=[
    ('.33','1.03713','.5547','.5548','1.627','.000558','.493','.0000017'),
    ('.40','1.06270','.7170','.7171','1.852','.0003135','.343','.0000001'),
]
def run():
    result={}
    for args in cases:
        row=certify(*map(F,args))
        result[args[0]]=row
        print(args[0],row["tail_rate"],row["camera"],flush=True)
    return result
if __name__=='__main__':
    receipt=here/'checked.json';d=run()
    if '--write'in sys.argv:
        with receipt.open('x',encoding='ascii')as f:json.dump(d,f,indent=2);f.write('\n')
    else:assert d==json.loads(receipt.read_bytes())
