"""Variance of the squared Hodge force, three graph partitions."""
from pathlib import Path
from fractions import Fraction as F
import json
from math import factorial as fac,comb,isqrt
from collections import Counter,defaultdict
from functools import cache
from itertools import product
here=Path(__file__).resolve().parent
assert __debug__
def read(name):return json.loads((here.parent/(name+'.json')).read_bytes())
def root(x):
    s=10**28
    return F(isqrt((x.numerator*s*s)//x.denominator)+1,s)if x else F()
def raw(data=None):
    if data is None:data=read('local_residual/bins')
    N=data['counts']
    b=defaultdict(Counter)
    for m in range(5):
        for j,row in enumerate(data['blocks'][f'0_{m}']):
            for h,i,k,n in row:
                assert not i
                if h!=1:b[h,m,j][k]+=F(n,data['grid'])
    @cache
    def z(h,i,j,l):
        a=b[h,i,i-l];y=b[h,j,j-l]
        return sum(x*y[k]/N[k]for k,x in a.items())
    groups=Counter();val=Counter()
    pairs=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]
    for l,w,x,y,u,v in product(range(5),repeat=6):
        if not (w+x+y+u):continue
        d=l+w+x,l+y+u,v+y+w,v+u+x
        if max(d)>4:continue
        coeff=F(1)
        for i in d:coeff*=fac(i)
        for i in [l,w,x,y,u,v]:coeff/=fac(i)
        A=[]
        for (a,b0,c,e),(h,i,j) in zip(pairs,[(0,l,v),(2,w,u),(2,x,y)]):
            A.append(z(h,d[a],d[b0],i)*z(h,d[c],d[e],j))
        for i,T in enumerate([A[0],min(A)]):
            val[i,w+x+y+u]+=root(T)*coeff
        groups[w+x+y+u]+=1
    return val,groups
