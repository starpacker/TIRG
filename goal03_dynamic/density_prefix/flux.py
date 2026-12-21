"""Fourth centered moment of |U|^2 under the comparison law, integer upper."""
from fractions import Fraction as F
from math import factorial as fac, isqrt,prod
from itertools import product,combinations
from collections import defaultdict
import json
from pathlib import Path
here=Path(__file__).resolve().parent
n=123
eps=10**10
def up(x):
    i=isqrt(x.numerator//x.denominator)
    return i+(i*i<x)
def ceil(x):
    return -(-x.numerator//x.denominator)
def fmt(x,d=18):return f'{ceil(F(x)*10**d)//10**d}.{ceil(F(x)*10**d)%10**d:0{d}d}'
def ur(x):return F(up(x*10**48),10**24)
def kernels():
    vec=[k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9]
    assert len(vec)==n
    K=[9*sum(a*a for a in k) for k in vec]
    q=[F('2.974')+k for k in K]
    groups=defaultdict(list)
    b=[[0]*n for _ in range(n)]
    d0=F()
    for i,j in product(range(n),repeat=2):
        v=tuple(a+c for a,c in zip(vec[i],vec[j]))
        groups[v].append((i,j))
        t=9*sum(a*a for a in v)
        if t>81:continue
        numer=(K[i]-t)*q[i]+(K[j]-t)*q[j]
        y=numer**2/(2500*(q[i]+q[j]+t+F('2.974'))**2*q[i]*q[j])
        d0+=2*y
        b[i][j]=(1 if numer>=0 else -1)*up(y*eps**2)
    # Ordered whitened H_2 and H_4 kernels, trace masses by number of free indices and their momentum.
    d=[4*sum(x*x for x in v) for v in b]
    m1=[0]*n
    m2={}
    def edge(i,j,k,l):return b[i][j]*b[k][l]
    for v,pairs in groups.items():
        mass=0
        for i,j in pairs:
            for a,c in pairs:
                k,l=122-a,122-c
                h=abs(edge(i,j,k,l)+edge(i,k,j,l)+edge(i,l,j,k))
                h+=abs(b[i][j])+abs(b[k][l])+abs(b[i][k])+abs(b[j][l])+abs(b[i][l])+abs(b[j][k])
                m1[i]+=h*h
                mass+=h*h
        m2[v]=mass
    assert sum(m1)==sum(m2.values())
    p2={v:F(x*x,eps**4) for x,v in zip(d,vec)}
    p4={v:F(x,9*eps**4) for x,v in zip(m1,vec)}
    p42={v:F(x,9*eps**4) for v,x in m2.items()}
    p20={(0,0,0):sum(p2.values())};p40={(0,0,0):sum(p4.values())}
    return d0,{2:[p20,p2,p20],4:[p40,p4,p42,p4,p40]}
def walk(B):
    # Every four-vertex Wick diagram, no self-loops. Match two pairs before Cauchy.
    out=defaultdict(F)
    dims=(2,4)
    dot={}
    for a,b in product(dims,repeat=2):
        for j in range(min(a,b)+1):
            dot[a,b,j]=sum(w*B[b][j].get(x,0) for x,w in B[a][j].items())
    for deg in product(dims,repeat=4):
        a,b,c,d=deg
        for i in range(min(a,b)+1):
            for j in range(min(a-i,c)+1):
                l=a-i-j
                m=sum(deg)//2-a-d+l
                r,s=b-i-m,c-j-m
                if min(m,r,s)<0:continue
                assert l+r+s==d
                mult=prod(fac(h) for h in deg)//prod(fac(h) for h in (i,j,l,m,r,s))
                y=min(dot[a,b,i]*dot[c,d,s],dot[a,c,j]*dot[b,d,r],dot[a,d,l]*dot[b,c,m])
                out[deg.count(4)]+=mult*ur(y)
    return dict(m4=fmt(sum(out.values())),diagrams={str(i):fmt(v) for i,v in sorted(out.items())})
def report():
    d,B=kernels()
    return dict(mean=fmt(d),var=fmt(2*sum(B[2][0].values())+24*sum(B[4][0].values())),**walk(B))
if __name__=='__main__':
    z=report();print(json.dumps(z,indent=1))
    if (here/'flux.json').exists():assert z==json.loads((here/'flux.json').read_text())
