"""Simultaneous high-degree stationary-density weights. No truncation of r."""
from pathlib import Path
import json,sys
from itertools import product,combinations
from fractions import Fraction as F
from functools import cache
from math import prod,factorial,isqrt
from collections import Counter
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_multiply'))
import price as p
assert __debug__
R=144
C=F('1.02')
rho=1-F(1,10**17)
K=tuple(9*sum(i*i for i in x) for x in product(range(-3,4),repeat=3) if sum(i*i for i in x)<=9)
q=tuple(1487+500*k for k in K)
assert len(K)==123 and K[61]==0 and K==tuple(p.c.Q)
points=[x for x in product(range(-3,4),repeat=3) if sum(i*i for i in x)<=9]
W=tuple(a+32*b+1024*c for a,b,c in points)
mop={w:t for w,t in zip(W,q)}
N=tuple(F(2000*k,t) for k,t in zip(K,q))
S=p.limits(R,C)
e=1-p.eta
sqrt=p.sqrt
up=p.up
def read(name):return json.loads((here.parent/(name+'.json')).read_bytes())
@cache
def coefficients(f='high'):
    if f=='none':return F(),F()
    v=read('density_multiply/checked')['if144']['forms'][f]
    case=read('density_multiply/'+f)
    assert case['shell']==0 and F(case['lam'])==2*p.eta
    # B and b from same auxiliary form, check the rounded change.
    summary=read('density_multiply/checked')['certificates'][f]
    change=F(summary['B_upper'])/2-p.b
    assert 0<=change<=F(v['change'])
    return rho*F(case['w'])/2, change
def metric(f='high',k=F(0),a=F('.95'),u=F()):
    assert 0<=k<e and 0<=a and 0<=u
    w,d=coefficients(f)
    t=e-k
    c0=p.b+t*R*(C-1)-2*a*p.a0+a*a*p.d0+d*((1-a)**2+a*a*p.U0)
    c1=2*a*sqrt(p.p2+2*d*p.U1+d*d*p.U0)
    c2=d+p.b-t*R+u
    upper=p.quadratic(c0,c1,c2,S)
    return t,w,k,u,upper
def rate(H):return F(sum(q[i] for i in H),500)
def number(H):return sum(N[i] for i in H)
@cache
def old(p,m):
    if m==1:return mop.get(p,10**9)
    return min(old(p-w,m-1)+x for w,x in mop.items())
def unreachable(H):
    """Sufficient test for no low LU arriving at H."""
    v=sum(q[i] for i in H)
    if v<=R*500:return False
    for l in (3,2,1):
        for U in set(combinations(H,l)):
            x=v-sum(q[i] for i in U)
            if x+1487>=R*500:continue
            p=sum(W[i] for i in U)
            if any(x+old(p,m)<R*500 for m in range(1,5-l)):return False
    return True
def price(H,mt=None):
    assert len(H)>4
    t,w,k,u,B=mt or metric()
    v=rate(H)
    D=w*number(H)+k*v+u
    if unreachable(H):D+=t*(v-R)
    return B*v/D if D else None
def universal():
    out={}
    mt=[metric(),metric('none',F('.03'))]
    base=F('154.964217435916632')
    t,w,k,u,B=mt[0]
    tab={K[i]//9:N[i]for i in range(len(K))}
    # For each fixed nonzero count l and kinetic sum j, min count price
    # and min remaining cost if as many as 3 legs are removed.
    states={():F()}
    for l in range(11):
        if l:
            states={tuple(sorted(h+(j,))):x+y for h,x in states.items() for j,y in tab.items() if j}
        if l==1:continue
        for n in (9,10):
            if l>n:continue
            z=n-l
            group=(n,'Y>=3'if z>=3 else 'Y<=2')
            val=out.setdefault(str(group),{})
            buckets={}
            for h,m in states.items():
                r=sum(h)
                if r%2:continue
                v=F(1487*n,500)+9*r
                miss=(v-9*sum(h[-3:])-2*F('2.974')>=R)
                charge=w*m+(t*(v-R) if miss else 0)
                b=min(B*v/charge,base) if charge else base
                key=(r,miss)
                buckets[key]=max(buckets.get(key,F()),b)
            def mx(a):return up(max(a,default=F()))
            val[str(z)]=dict(all=mx(buckets.values()),
                guaranteed_miss=mx(y for (r,m),y in buckets.items()if m),
                possibly_reachable=mx(y for (r,m),y in buckets.items()if not m),
                below=mx(y for (r,m),y in buckets.items()if F(1487*n,500)+9*r<R))
    return dict(by_zero=out,metric=[list(map(up,t))for t in mt])
if __name__=='__main__':
    data=universal()
    print(json.dumps(data,indent=1))
    dest=here/'bounds.json'
    if '--write' in sys.argv:
        with dest.open('x',encoding='ascii') as f:json.dump(data,f,indent=1);f.write('\n')
    elif dest.exists():assert json.loads(dest.read_bytes())==data
