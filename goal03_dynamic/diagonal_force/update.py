"""Combine independent force-cross and dual transport prices."""
from fractions import Fraction as F
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'tilted'))
from fields import module
from install import load
import score
from score import c
def new_table():
    x=load('tilted/single')
    for key,s in load('diagonal_force/checked').items():
        k={'a':'9','d':'18','c':'45'}[key[0]]
        j=int(key[1])
        x[k][j]=str(min(F(x[k][j]),c_rt(F(s['upper']))))
    return x
def c_rt(t):
    from math import isqrt,ceil
    return F(isqrt(ceil(t*10**44)-1)+1,10**22)
def shifted():
    old=score.get
    base=new_table()
    def read(name):
        if name=='strong_angular/force':return {k:dict(rms=v) for k,v in base.items()}
        return old(name)
    c.get=read
    data=load('tilted/score')
    for model in ('split','next'):
        for key,y in c.run(model).items():
            d=data[key]
            d['bound']=c.up(min(F(y['bound']),F(d['bound'])))
    return data
def price():
    m=module('tilted/prices')
    raw=m.load
    table=new_table()
    rev=shifted()
    m.load=lambda k:table if k=='tilted/single' else rev if k=='tilted/score' else raw(k)
    if '--pairs' in sys.argv:return m.calculate()
    m.load=lambda k:load('diagonal_force/pairs') if k=='tilted/pairs' else table if k=='tilted/single' else raw(k)
    data=m.final()
    old=raw('tilted/prices')
    for a,b,y in zip(data['pairs'],old['pairs'],load('tilted_dual/upper'),strict=True):
        a['drift']=c.up(min(F(a['drift']),F(y)))
        a['gradient']=c.up(min(F(b['gradient']),F(a['gradient'])))
    data['force_rms']=table
    data['score']={k:d['bound'] for k,d in rev.items()}
    return data
if __name__=='__main__':
    assert __debug__
    print(json.dumps(price(),indent=1))
