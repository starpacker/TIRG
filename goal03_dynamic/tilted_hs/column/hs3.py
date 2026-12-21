"""Columnwise Sylvester prices, including the coupled degree-3 and degree-4 Gram."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from math import ceil,isqrt
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import hs
from hs import C,n,s,Q,rr,D,W,T,bounds,rt,div
assert __debug__
v=json.loads((here/'rows.json').read_text())

def conditional(j):
    lm=[]
    A=[]
    B=[]
    diag=0
    for p,mult in zip(C['pivots'],C['sizes'],strict=True):
        a,b=bounds(j,p)
        k=s*n*n
        l=isqrt((k+a)*Q**2//k)
        u=rt((k+b)*Q**2,k)
        assert l>0
        A.append(Q-div(Q**2,l))
        B.append(Q-Q**2//u)
        diag+=mult*max((u-Q)**2,(Q-l)**2)
        lm.append(max(div(Q**4,l*(l+rr)**2),div(Q**3,4*l*l)))
    assert max(lm)<=Q
    def poly(t):return [sum(x*y for x,y in zip(z,lm,strict=True)) for z in zip(*t,strict=True)]
    total=div(diag,Q)+div(bounds(j,poly(v['mean']))[1],n*n*s*s)
    assert total>0
    var=op=0
    for mult,d,h in v['actions']:
        l,u=bounds(j,poly(d))
        l+=n*n*s*sum(c*t for c,t in zip(A,h,strict=True))
        u+=n*n*s*sum(c*t for c,t in zip(B,h,strict=True))
        var+=mult*max(l*l,u*u)
        op=max(op,abs(l),abs(u))
    a2=rt(var,2*(n*n*s*s)**2)
    g=[0]*3
    q4=0
    for a,b,t,d in v['high']:
        w=lm[a]*lm[b]
        for i,u in enumerate(t):g[i]+=u*w
        q4+=d*w
    q3=bounds(j,g)[1]
    assert min(q3,q4)>=0
    a3=rt(q3,6*n*n*s**4)
    a4=rt(q4,24*s**4)
    return hs.chain_costs()([total,0,a2,a3,a4],div(op,2*n*n*s*s))

@cache
def cells():
    return [(hs.z2(j),hs.prob(j),conditional(j)) for j in range(-T*n,T*n)]

@cache
def parts(p,delta):
    k=p//2
    items=[]
    for z,probability,r in cells():
        x=r[k]
        y=r[2*k]-x*x
        assert y>=0
        extra=min(x,ceil(delta*x)+rt(y*delta.numerator,delta.denominator))
        items.append((z,div(probability*(x-extra),Q**k),div(probability*extra,Q**k)))
    return items

def bound3(p,c,L,delta=0,independent=True):
    hs.even(p)
    c,L,delta=map(hs.rat,(c,L,delta))
    assert c>=0 and L>=0 and 0<=delta<=1
    cv,lv=int(c*W),int(L*W)
    k=p//2-1
    full=F(hs.S[str(p)]['HS'])
    old2=F(hs.S[str(2*p)]['HS'])**p
    lost=old2*F(rt(hs.expneg(T*T,2)*D),D)
    tot=0
    for z,g,b in parts(p,delta if independent else F()):
        m=W+cv*min(z,lv)//W
        tot+=b+div(g*W**k,m**k)
    a=hs.root(F(tot,D)+lost,p)+F(hs.M[str(p)]['error'])
    if not independent and delta:
        inc=old2*F(rt(delta.numerator*D**2,delta.denominator),D)
        a=hs.root(a**p+inc,p)
    return min(full,a)

def table3(c,L,delta=0,independent=True):
    return {p:bound3(p,c,L,delta,independent) for p in range(4,15,2)}
if __name__=='__main__':
    def fmt(x):
        u=ceil(x*10**16)
        return f'{u//10**16}.{u%10**16:016d}'
    old=hs.read('tilted_hs/checked')['chains']
    print(json.dumps({key:{p:fmt(a) for p,a in table3(*key.split('_')).items()} for key in old},indent=1))
