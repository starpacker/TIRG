"""Affine launch upper moments from the tracked T4 reconstruction. No physical draws."""
from pathlib import Path
import sys,io,json,contextlib,runpy
from functools import cache
from fractions import Fraction as F
from math import prod,comb,factorial as fac,ceil,lcm
from collections import Counter
here=Path(__file__).resolve().parent
base=here.parents[1]/'goal03r4_next'
sys.path[:0]=[str(base/k)for k in ('affine_review','tangent_source','tangent_radial')]
import coeff as c
from envelope import contractions
from price import rt
assert c.names[61]==(0,0,0)
rates=[F('1.6')+c.K[a]for a in c.names]
@cache
def point(i):
    a=F(i,64)
    p=sum(a**h/fac(h) for h in range(64))
    return prod(t/(t+a)for t in rates[:61])/p
@cache
def mean(k,n):
    if k==0:return F(1)
    if k>0:
        def cub(j):return (j==1)+fac(j-1)*(sum(t**(-j)for t in rates[:61])+n/min(rates[:61])**j)
        return sum(comb(k-1,t-1)*cub(t)*mean(k-t,n) for t in range(1,k+1))
    k=-k
    # Dropping all extras increases the inverse moment.
    r=sum(ceil(point(i)*((i+1)**k-i**k)*10**33/(64**k*fac(k)))for i in range(18*64))
    return F(r,10**33)+sum(F(18**t,fac(t))for t in range(k))/sum(F(18**t,fac(t))for t in range(64))
def convolution(u,v):
    z=Counter()
    for p,x in u.items():
        for q,y in v.items():z[p+q]+=x*y
    return z
def start():
    with contextlib.redirect_stdout(io.StringIO()):
        W,D,L,z,_=c.rec()
        d=runpy.run_path(str(base/'tangent/price.py'))
        p=d['receipt']()
        assert p[1]<d['R']('.00960804')**2
    i=c.names[61]
    C,R,a=map(F,('.06266','.10535','.49216'))
    assert z>c.I('.03137')and z<c.I('.03138')
    assert c.I('-.000768')<D[i]<c.I('-.000767')
    assert c.I('.168')<L<c.I(C+R)
    lo=min(F(3*v.a,c.S) for k,v in W.items()if i in k and k!=(i,i,i))
    assert all(3*v<c.I(C/2)for k,v in W.items()if i in k and k!=(i,i,i))
    lower=max(0,(F('.492')*min(2*lo,F('.168'))-F('.000768')/F('.168'))/6)
    upper=a*(C+R)/6
    rows=Counter()
    for j,k,l in c.tri:
        if 61 in (j,k,l):continue
        s=W[c.key(c.names[j],c.names[k],c.names[l])]
        y=max(abs(F(s.b,c.S)-lower),abs(F(s.a,c.S)-upper))
        rows[j]+=y*y/(rates[j]*rates[k]*rates[l])
    v=sum(rows.values())
    assert max(rows.values())<=F('.116')**2*v
    def chaos(j):
        g=F(contractions((0,0,j),116),1000**j)*v**(j//2)
        return min(g,108*v*v+3240*sum(t*t for t in rows.values()))if j==4 else g
    r={0:C,-1:R}
    B={1:a*C*C,0:2*a*C*R,-1:a*R**2-F('.000767')}
    assert min(B.values())>0
    orig={2:F('.00960804')}
    raw={}
    for n in (4,6,8):
        t=F()
        for j in range(0,n+1,2):
            x={0:1}
            for k in range(n):x=convolution(x,r if k<j else B)
            mj=sum(s*mean(i,3*j//2 if i>0 else 0)for i,s in x.items())
            t+=comb(n,j)*mj*chaos(j)*prod(range(1,n-j,2))/rates[61]**((n-j)//2)
        raw[n]=rt(F('2.74')*t,n)
        orig[n]=F(ceil(raw[n]*10**7),10**7)
    assert list(orig.values())[1:]==list(map(F,('.0215111','.0239232','.0266292')))
    bright={2:orig[2]}
    for n in (4,6):
        bright[n]=min(rt(orig[2]**(2*(j-n))*raw[j]**(j*(n-2)),n*(j-2))for j in raw if j>=n)
    return orig,bright
if __name__=='__main__':
    assert __debug__
    for a in start():print({k:float(x)for k,x in a.items()})
