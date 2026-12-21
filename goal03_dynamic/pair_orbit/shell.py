"""Directional subgroup RMS field powers under the common Stein coupling."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import prod,comb,factorial
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'joint'))
import lag
import moments as mm
from lag import up,out,load,Q
assert __debug__
for r,row in load('u_project/checked')['order'].items():
    mm.norms[int(r)]=min(mm.norms[int(r)],F(row['s_root'])**int(r))
assert not mm.angle.cache_info().currsize

@cache
def chi(groups,d,b):
    if groups==1:return F(factorial(d*b))
    return sum(comb(b,i)*factorial(d*i)*chi(groups-1,d,b-i) for i in range(b+1))

@cache
def mixed(k,m,d,a,b):
    q=mm.mass+k
    return chi(m//2,d,b)*(F(2,m)/q**d)**b*sum(
        comb(a,j)*mm.sm.gauss(1,a-j)*(2/q)**j*prod(range(d*b,d*b+j))
        for j in range(a+1))

def around(v):
    z=int(v)
    return ((z,F(1)),) if v==z else ((z,z+1-v),(z+1,v-z))

@cache
def nonzero(k,m,d,v,l,y):
    if not v+l:return F(1)
    return prod(up(mixed(k,m,d,a,b),i*j*y) for a,i in around(v/(2*y)) for b,j in around(l/(2*d*y)))

@cache
def item(k,m,d,a,b,g,v,t,l):
    n=t+a+b
    options=[]
    for r in range(2,15,2):
        if n>r or n==r and g+v+l:continue
        x=F(n,r)
        y=1-x
        w=mm.angle(a,b,tuple(t*(k==i) for i in mm.K),r)
        w*=up(F(1,2),F(t,2))*up(F(2,m),F(t,2*d))*up(F(m,lag.n[k]),min(x,F(t,2)))
        if t and n==t and r>=4:
            if r>=2*d:w=min(w,F(mm.dt['leg'][str(k)][str(r)]['upper'])**t)
        options.append(w*mm.c.zero(g,y)*nonzero(k,m,d,v,l,y))
        if not n:break
    assert options
    return min(options)

@cache
def shell(k,m,p,n,d=1):
    return sum(comb(n,l)*mm.delta**(n-l)*comb(2*l,a)*comb(2*(n-l),b)*comb(p,t)*
            item(k,m,d,a,b,2*l-a,2*(n-l)-b,t,p-t)
            for l in range(n+1) for a in range(2*l+1) for b in range(2*(n-l)+1)
            for t in range(p+1))
