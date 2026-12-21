"""Signed visible price with simultaneous physical O and cross-term bounds."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt,ceil
from functools import cache
import json
root=Path(__file__).resolve().parent
def load(name):return json.loads((root.parent/name).read_bytes())
data=load('vis_flow/visible.json')
V=F(load('channel/rescale.json')['full']['upper'])
tau=F(load('force_cv/checked.json')['norm_upper'])
lo,hi=[F(data['visible'][t]) for t in ('lower','upper')]
caps={F(k):F(v['upper']) for k,v in data['cross'].items()}
def up(x):
    d=10**20
    return F(isqrt(ceil(x*d*d)-1)+1,d) if x else F()
@cache
def C(s):
    if s<=0:return caps[F()]-2*s*hi
    if s>=F(1,3):return caps[F(1,3)]-2*(s-F(1,3))*lo
    if s in caps:return caps[s]
    a=max(t for t in caps if t<s)
    b=min(t for t in caps if t>s)
    return ((b-s)*caps[a]+(s-a)*caps[b])/(b-a)
@cache
def cross(g):
    g=F(g)
    return up(V*g*g+C(g))

def parab(a,b):
    assert b>=0
    t=tau if a>=0 else min(tau,-b/(2*a))
    return t*(a*t+b)

@cache
def envelope(y,visible_only=False):
    y=F(y)
    assert 0<=y<=1 and (not visible_only or y==1)
    base=V*(1-y)**2
    if not y:return base,base
    a=F(1,3) if visible_only else 2*y-1
    h=(2-y)/2
    direct=base+2*y*h*hi+min(parab(a-2*y*g,2*y*cross(g)) for g in
                                 [F(i,100) for i in range(34)]+list(caps))
    # Trial parameters only. Every candidate is a valid nonnegative upper bound.
    def bound(s,d):
        g=s+d*h
        return base+y*(g*g*V+C(s))/d+max(F(),a-2*y*g+y*d)*tau**2
    opts=[]
    for s in list(caps)+[F(-1,24),F(1,8)]:
        R=C(s)+V*s*s
        for L in (V*h*h,V*h*h+tau*tau*(1-2*h)):
            if L>0 and R>0:opts.append(bound(s,up(R/L)))
        if 2*h>1 and a>2*y*s:opts.append(bound(s,(a-2*y*s)/(y*(2*h-1))))
    return direct,min(opts)
@cache
def visible():return min(envelope(F(1),True))
@cache
def loss(y):return min(envelope(F(y)))

def show(x):
    y=ceil(x*10**15)
    return str(y//10**15)+'.'+str(y%10**15).zfill(15)
def run():
    def prices(y,t=False):
        a,b=envelope(y,t)
        return dict(separate=show(a),joint=show(b),upper=show(min(a,b)))
    return dict(visible=prices(F(1),True),loss={str(F(i,20)):prices(F(i,20)) for i in range(21)})
if __name__=='__main__':print(json.dumps(run(),indent=1))
