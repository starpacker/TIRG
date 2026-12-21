"""Initial Wick inputs from D_k times zero, one or two unchanged visible legs."""
from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from itertools import combinations,product
from functools import cache
from fractions import Fraction as F
from math import factorial as fac,comb,prod,ceil,isqrt
from collections import Counter
import sys,json,struct,ctypes as ct,tempfile,subprocess
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic_control'))
import lift as c
a,d,t=[c.id0[v] for v in ((1,0,0),(-1,-1,0),(1,2,0))]
K=[(v-1487)//500 for v in c.q]
assert all(c.q[i]==500*K[i]+1487 for i in range(123))
S=10**13
B=10**15
def inp(tag):
    P=Counter()
    specs={'F':[(t,[],1)],'G':[(a,[d,d],1),(d,[a,d],2)]}
    for out,legs,m in specs[tag]:
        for l in range(len(legs)+1):
            for L in combinations(range(len(legs)),l):
                C=bytes(legs[i] for i in L)
                A=c.without(legs,L)
                for k in range(4-l):
                    for U,v in c.vertex(out,C,k):
                        P[bytes(sorted(A+U))]+=m*v
    return {h:F(x,c.B)for h,x in P.items()if x}
@cache
def decay(rate,k):
    x=F(-rate,125000)*k
    z=sum(x**i/fac(i) for i in range(14))
    y=z+x**14/fac(14)
    assert 0<z<=y<=1
    return z,y
@cache
def terms(i,C):
    l=len(C)
    v=prod(F(500,c.q[y]) for y in C)
    den=sum(K[y]for y in C)-K[i]
    out=[]
    for k in range(4-l):
        n=l+k
        b=v*F(fac(n),fac(k))
        if n<2:
            b*=[c.S.bias,c.S.lin][n]
            y=1;z=0
        elif n==2:
            b/=3000;y=30*den-1236;z=30
        else:
            b/=-6;y=1;z=0
        out.append((k,b,y,z))
    return out
fmt=struct.Struct('<BB6siiqq')
def package(tag,start=F(),end=F(1)):
    data=bytearray()
    for h,x in inp(tag).items():
        t0=decay(c.rate(h),start)[1]
        t1=decay(c.rate(h),end)[0]
        for i,n in Counter(h).items():
            R=h.replace(bytes([i]),b'',1)
            for l in range(min(3,len(R))+1):
                split=Counter(bytes(R[j]for j in p)for p in combinations(range(len(R)),l))
                for C,m in split.items():
                    A=R
                    for y in C:A=A.replace(bytes([y]),b'',1)
                    for k,b,u,v in terms(i,C):
                        r=x*b*n*m*S
                        z,y=t0*r,t1*r
                        data.extend(fmt.pack(len(A),k,A,u,v,min(z,y)//1,ceil(max(z,y))))
    return data
if __name__=='__main__':
    for tag in ('F','G'):
        print(tag,Counter(map(len,inp(tag))),flush=True)
