"""Independent real polynomial and integer-minor audit of the face-diagonal certificate."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb,factorial,lcm
from pathlib import Path
import json
assert __debug__
# Real coordinates are 1, 2 cos(t), 2 sin(t), ..., 2 sin(4t).
# Polynomial keys give the powers of cos(t) and sin(t).
def basis(j,derivative=False):
    if not j:return {} if derivative else {(0,0):1}
    r=(j+1)//2
    sin=(j%2==0)
    a=2
    if derivative:
        a*=r if sin else -r
        sin=not sin
    return {(r-b,b):a*comb(r,b)*(-1)**(b//2) for b in range(int(sin),r+1,2)}
def times(f,g):
    out=defaultdict(int)
    for (i,j),a in f.items():
        for (k,l),b in g.items():out[i+k,j+l]+=a*b
    return out
def average(f):
    return sum(Q(a*factorial(i)*factorial(j),4**((i+j)//2)*factorial(i//2)*factorial(j//2)*factorial((i+j)//2))
               for (i,j),a in f.items() if not i%2 and not j%2)

def polynomial():
    p=defaultdict(Q)
    w=[Q(x,10000) for x in (6138,6057,6234,7068,8351,9586,10373,15686,20454)]
    J=range(9)
    # Projection of each product onto constant, cos(jt) and sin(jt).
    A={(i,r):[average(times(times(basis(i),basis(r)),basis(k))) for k in range(17)] for i,r in product(J,repeat=2)}
    for i,j,r,s in product(J,repeat=4):
        a=A[i,r]
        b=A[j,s]
        p[tuple(sorted((i,j)))+tuple(sorted((r,s)))]+=sum(
            x*y*w[(k+1)//2]/(2 if k else 1) for k,(x,y) in enumerate(zip(a,b)))
    for i,r,s in product(J,repeat=3):
        f=times(basis(i,True),times(basis(r),basis(s,True)))
        p[(i,)+tuple(sorted((r,s)))]-=2*average(f)
    for r,s in product(J,repeat=2):
        p[tuple(sorted((r,s)))]+=Q(1227,40)*average(times(basis(r,True),basis(s,True)))
    return p
def phases(i):
    if i is None:return [(None,0)]
    if not i:return [(0,0)]
    return [(abs(i)*2-1,0),(abs(i)*2,3 if i>0 else 1)]
def leading(M):
    d=lcm(*(x.denominator for row in M for x in row))
    A=[[int(x*d)for x in row]for row in M]
    p=1
    while A:
        h=A[0][0]
        assert h>0
        B=[]
        for i in range(1,len(A)):
            row=[]
            for j in range(1,len(A)):
                q,r=divmod(h*A[i][j]-A[i][0]*A[0][j],p)
                assert not r
                row.append(q)
            B.append(row)
        A=B
        p=h
def run():
    data=json.loads(Path(__file__).with_name('gram.json').read_text())
    p=polynomial()
    assert len(p)==45**2+9*45+45
    count=0
    for k,block in enumerate(data):
        M=[list(map(Q,row)) for row in block]
        L=[(j,k-j)for j in range(k-4,5)]
        if k in (1,2,3,4):L.append((None,k))
        assert len(M)==len(L) and all(len(row)==len(L) for row in M)
        leading(M)
        count+=len(M)
        for i,(u,v) in enumerate(L):
            for j,(w,x) in enumerate(L):
                assert M[i][j]==M[j][i]
                for (a,r),(b,s),(c,t),(d,h) in product(phases(u),phases(w),phases(v),phases(x)):
                    key=tuple(sorted(y for y in [a,b] if y is not None))+tuple(sorted((c,d)))
                    p[key]-=[1,0,-1,0][(r-s+t-h)%4]*(2 if k else 1)*M[i][j]
    assert not any(p.values())
    return dict(real_coefficients=len(p),leading=count,residual=0)
if __name__=='__main__':print(json.dumps(run(),indent=1))
