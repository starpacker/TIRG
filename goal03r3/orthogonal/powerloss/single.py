"""One complex plane. Keep the signed Hessian terms in the radial identity."""
from pathlib import Path
from functools import lru_cache
import sys
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(here.parent/'readout'))
import pair as P
from pair import M,K,beta,sqrt,R,iv,I,add,sub,neg
import window_action as W
from fractions import Fraction as F
h=R('.001')
j=I[0]
q=K[j]
assert q==10 and len(K)==123
zero=(0,0,0)
V0=P.var(zero)-4*M[j]/q**2
V2=P.var(add(j,j))-2*M[j]/q**2
assert V0>0 and V2>0
mu=R([(1/(q+beta/2)).a,(M[j]/q).b])
m=mu*q
def width(x,v):
    a=1+beta/(2*q)
    t=v+x*x
    assert v<M[j] and t<2*M[j]
    b=2*v/q-sqrt((M[j]-v)*V0)
    y=t/q-sqrt((2*M[j]-t)*V2)
    C=(1+a*x)/2+(b+y)/(4*q)
    # C and both of its new terms are increasing in variance.
    return (P.residual(j)+2*a*x-C)/a**2

@lru_cache(None)
def variance():
    lo=0
    hi=10**7
    while hi-lo>1:
        k=(hi+lo)//2
        t=R(k)/10**7
        if t>M[j] or t+m.a**2>2*M[j]:hi=k
        elif width(m,t).b<t:hi=k
        else:lo=k
    assert R(hi)/10**7<M[j]
    return (R(hi)/(10**7*q*q)).b

def D2(vmin):
    t=vmin+mu.a**2
    b=2*variance()+sqrt((M[j]-q*q*vmin)*V0)/q
    y=(variance()+mu.b**2)+sqrt((2*M[j]-q*q*t)*V2)/q
    return (1+(1+q*mu.b+mu.b*beta.b/2)/2+(b+y)/4).b
@lru_cache(None)
def data():
    v=variance()
    d=W.c.moments()
    assert v<d['var'] and mu.a>d['l1'] and mu.b<d['hi']
    d2=d['D2']
    for _ in range(5):
        vm=(mu.a**2/(d2-1)).a
        d2=min(d2.b,D2(vm))
    vm=(mu.a**2/(d2-1)).a
    assert 0<vm<v and v+mu.b**2<d['U'][2]
    return d,d2,vm,v
if __name__=='__main__':
    d,d2,vm,v=data()
    print('mean lower and upper',mu)
    print('variance lower, upper, old upper',vm,v,d['var'])
    print('D2 old, new',d['D2'],d2)
    print('jump old',d['jump'])
