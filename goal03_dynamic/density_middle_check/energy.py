"""Exact pair blocks on zero-momentum rank six, including damped Jacobi."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
from itertools import product
from collections import defaultdict
import json,sys
here=Path(__file__).resolve().parent
m=F(1487,500)
beta=F(103,125)
Q={i:m+9*sum(x*x for x in i)for i in product(range(-3,4),repeat=3)if sum(x*x for x in i)<=9}
lin=m-1-beta**2/2-sum(1/q for q in Q.values())/2
bias=-beta-beta**3/6+sum(((q-m)/50-beta/2)/q for q in Q.values())
assert lin<0
def root(x):
    assert x>=0
    k=10**24
    return F(isqrt(x.numerator*k*k//x.denominator)+1,k)if x else F()
def up(x):
    k=10**18
    v=-(-x*k//1)
    return str(v//k)+'.'+str(v%k).zfill(18)
def evaluate(theta,damp,tilt=False):
    blocks=defaultdict(lambda:[F(),F(),F()])
    low=None
    for i,q in Q.items():
        for j,r in Q.items():
            k=tuple(x+y for x,y in zip(i,j))
            K=9*sum(x*x for x in k)
            p=q+r
            d=p+theta*(F(2,5)*(p-2*m)-F(K,2))
            assert d>0
            low=d if low is None else min(low,d)
            g=blocks[k]
            if tilt:
                g[0]+=root(q*r)/(q*r*d)
                g[1]+=p/(q*r*d)
                g[2]+=root(1/(q*r))*p*p/(q*r*d)
            else:
                for h in range(3):g[h]+=p**h/(q*r*d)
    z=defaultdict(dict)
    for k,(a,b,c)in blocks.items():
        f=F(5,2)
        s2=f*f*a*c
        s=root(s2)
        t=f*b
        z['norm'][k]=s+abs(lin)/m
        z['largest_real'][k]=(s-t)/2
        z['minus_smallest_real'][k]=(s+t)/2+abs(lin)/m
        z['imag'][k]=root(s2-t*t)/2
        x=1-damp
        z['relaxed_norm'][k]=(root((2*x-damp*t)**2+damp**2*(s2-t*t))+damp*s)/2+damp*abs(lin)/m
    y={l:max(v.values())for l,v in z.items()}
    y['inverse']=1/(1-y['largest_real'])
    y['sector_slope']=y['imag']/(1-y['largest_real'])
    return dict(theta=str(theta),damp=str(damp),tilt=tilt,min_pair=str(low),blocks=len(blocks),
                maxima={k:list(max(v,key=v.get))for k,v in z.items()},upper={k:up(v)for k,v in y.items()})
def run():
    data=[evaluate(F(),F(637,1000)),evaluate(F(43,25),F(89,125)),
          evaluate(F(43,25),F(819,1000),True)]
    a=data[1]['upper']
    assert F(a['norm'])<F('.749')and F(a['relaxed_norm'])<F('.515')
    assert F(a['largest_real'])<F('.1491')and F(a['inverse'])<F('1.176')
    assert F(data[2]['upper']['relaxed_norm'])<F('.18832')
    assert (max(Q.values())/m)**3<151**2
    return dict(lin=str(lin),bias=str(bias),certificates=data)
def compare(d,name):
    p=here/name
    if '--store'in sys.argv:
        with p.open('x',encoding='utf8')as f:json.dump(d,f,indent=1);f.write('\n')
    else:assert json.loads(p.read_bytes())==d
    print(json.dumps(d,indent=1))
if __name__=='__main__':compare(run(),'norms.json')
