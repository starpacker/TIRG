"""Deterministic price of one-field substitution, no new events.
Only weighted's single-field F (at times 48:64, end excluded).
"""
from fractions import Fraction as F
from math import factorial
from functools import lru_cache
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[2]/'goal03r18'))
from clock import iv,R,rr,probability,quantile
iv.dps=36
sq=iv.sqrt
cap=F('2.24')
power=F(15,11)
p=rr(power)
def coeff():
    q=(10,19,46)
    a=[1-F('.000975')*(j+F('1.67')) for j in q]
    b=[a[j-1]*a[(j+1)%3] for j in range(3)]
    t=[x**4-y**4 for x,y in zip(a,b)]
    c0=F('-.115')
    c=[c0,(F('.92')*t[2]-c0*t[0])/t[1],F('-.92')]
    assert sum(x*y for x,y in zip(c,t))==0
    return q,[rr(abs(x)) for x in c]
def fhigh():
    q,c=coeff()
    n=(3,6,12)
    d4=list(map(R,['.474314','.455066','.435090']))
    g4=list(map(R,['.549428','.549526','.550011']))
    price=R('.0026')
    def radial(j,k):
        return R(factorial(j-1+k)//factorial(j-1))**(R(1)/60)
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        u=radial(n[j]+n[k],60)/(2*sq(R(12*q[j]*q[k])))
        v=radial(n[i],30)/sq(R(n[i]*q[i]))
        price+=c[i]*(u*d4[i]+v*g4[i])
    return price
@lru_cache(None)
def z(x):
    # The candidate is checked by the lower Mills continued fraction in clock.
    return quantile(probability(x)/2)
scale=1/sq(2*iv.pi)
def upper(t):
    assert t>0
    # Upper continued fraction, two levels.
    return scale*iv.exp(-t*t/2)*(t*t+2)/(t*(t*t+3))
def tail(q,d):
    return upper(q-d)+upper(q+d)
def quote(D,block=2):
    D=F(D)
    assert D<=cap and D>=F('.7') and D*50==int(D*50)
    b=rr(D/64)
    grid=[F(j,50) for j in range(int(D*50),125)]
    grid += [F(j,10) for j in range(25,141)]
    assert grid[0]==D and grid[-1]==14
    tailcap=rr(cap)
    base=iv.exp(2*b)
    def jump(a):
        delta=iv.exp(2*a)+base-2*iv.exp(2*sq(a*b))
        assert delta>0
        return delta**(p/2)
    hits=(base-1)**(p/2)
    x=[R(0)]+[jump(rr(t/64)) for t in grid[1:]]+[jump(tailcap)]
    layer=[(z(t),r-l) for t,l,r in zip(grid,x,x[1:])]
    assert all(dx>0 for _,dx in layer)
    total=R(0)
    for i0 in range(0,63,block):
        # i = number of preceding steps, i=0,...,62.
        # Round upward only on the Gaussian clock and on the hit probability.
        end=min(i0+block-1,62)
        d=p*sq(2*end*b)
        zh=z(64*cap/(end+1))
        loss=hits*tail(zh,d)+sum(dx*tail(q,d) for q,dx in layer)
        times=sum(min(16,63-i) for i in range(i0,end+1))
        total+=times*loss**(1/p)
    return total*iv.exp((p-1)*tailcap)*fhigh()/16
if __name__=='__main__':
    print('single-field F 15/4 upper',fhigh().b,flush=True)
    for d in sys.argv[1:] or ['.7','.8','.9','1','1.3','1.7','2']:
        print('D, average transfer upper',d,quote(d).b,flush=True)
