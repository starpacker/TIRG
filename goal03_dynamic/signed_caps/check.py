"""Use analytic contractions and midpoint dissipation on the original 32 parts."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from math import ceil,factorial
from functools import cache
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'gram_tail'))
import cert as c
from cert import r,k,b,m,factors,rt,read,down,up
assert __debug__ and c.here==here.parent/'gram_tail'
P4=F(read('p_wick/checked')['with_momentum']['fourth_upper'])
R6=F(read('r_wick/checked')['moment6'])
assert 0<R6<F('.000061')
@cache
def tail():return c.shifts()
def pay(extra,price):
    net=F('.72')*c.lam*(F(read('static_tail/checked')['threshold'])-price)
    six=F(read('free_mean/account')['six_zero_dynamic_upper'])
    z=read('zero_bridge/physical')
    ph=net*F(z['curvature_fraction_retained'])+F(z['Y_and_powers_lower'])-six
    return dict(**extra,S_upper=up(price),K00_lower=down(net),J6_net_lower=down(net-six),partial_lower=down(ph))
def old(n,cap):
    c.a=F('.16')
    c.p=F(19,5)
    c.cp=F('.015')
    c.cr=F('2.1')
    c.endpoint.cache_clear()
    c.far()
    assert (500/c.p)**c.p.denominator < 359**(c.p.numerator-c.p.denominator)
    q=list(c.cells(c.a))
    stat=359*(cap/(359-cap)-F(7,n)*(1-1/c.p))
    total=(stat+c.cp*P4+c.cr*R6+tail())/(1-c.a)
    return pay(dict(cells=len(q),least_slack=down(min(q)),p=str(c.p),a=str(c.a),
              cp=str(c.cp),cr=str(c.cr),product=up(stat)),total)
def sum_powers():
    U=1<<52
    n=0
    moments=[0]*8
    peak=0
    for i in range(32):
        with np.load(here.parents[1]/'goal03r16/raw'/f'part{i:02d}.npz') as z:
            a=z['y'][:,0]
            assert a.shape==(10000,) and np.isfinite(a).all() and np.min(a)>=0
            v=[ceil(x*U) for x in a]
            peak=max(max(v),peak)
            term=v
            for j in range(1,8):
                moments[j]+=sum(term)
                term=[x*y for x,y in zip(v,term)]
            n+=len(v)
    assert n==320000 and peak<=U
    return n,[F(x,U**j) for j,x in enumerate(moments)],F(peak,U)
def calc(C,cp,cr,w,info):
    # For the excess branch d=1, coefficient of b'^2-b^2 is w.
    c.cp,c.cr=map(F,(cp,cr))
    w=F(w)
    A,E=factors(F(1))
    z=(2*b*w*r)**2
    assert A*rt(1/z**2,3)/3+F(9,10)*E*rt(1/z,10)<m/r-1/(4*w*r*r)
    peak=c.peak(F(1))
    assert peak<C
    n,pow_sum,high=info
    y=(7+sum(pow_sum[j]/(j*C**j) for j in range(1,7))+
       pow_sum[7]/(7*C**6*(C-high)))/n
    assert 0<y<1
    stat=C*y*(1-y/2+y*y/6)
    return pay(dict(cp=cp,cr=cr,w=str(w),peak=up(peak),product=up(stat),
        overshoot=up(w*tail()+c.cp*P4+c.cr*R6)),stat+w*tail()+c.cp*P4+c.cr*R6)
def run():
    n,_,_,cap=c.archives()
    first=old(n,cap)
    data=sum_powers()
    checks={72:('.011','1.82',1),135:('.003','.34',2),151:('.002','.29',2)}
    prices={str(C):calc(C,*params,data) for C,params in checks.items()}
    assert min(prices,key=lambda s:F(prices[s]['S_upper']))=='72'
    additional=F('.002735646')
    assert additional*sum(F(7)**j/factorial(j) for j in range(41))>3
    prior=read('b_support/latest')
    risk={k:up(F(prior[k])+additional) for k in ('conditional_failure_upper','conditional_failure_including_comparisons')}
    return dict(ordinary=first,additional=prices,additional_risk=up(additional),**risk,
                full_sign=None,gate_D=False,reopen=False,confirmation=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
