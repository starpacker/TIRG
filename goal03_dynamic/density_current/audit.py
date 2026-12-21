"""Verify the translated score by exact coefficient identities on all Fourier words."""
from fractions import Fraction as F
from functools import cache
m0=F('2.974')
lam=F('1.36522958')
@cache
def vel(K,a,b):return ((a+m0)*(a-K)+(b+m0)*(b-K))/(K+a+b+3*m0)

import itertools as it
from collections import Counter,defaultdict
from pathlib import Path
import json
assert __debug__
def minors(matrix):
    n=len(matrix);piv=1
    for i in range(n):
        m=matrix[i][i]
        assert m>0
        for j in range(i+1,n):
            for k in range(i+1,j+1):
                t,r=divmod(matrix[j][k]*m-matrix[i][j]*matrix[i][k],piv)
                assert r==0
                matrix[j][k]=matrix[k][j]=t
        piv=m
    return n
def energy(k):return 9*sum(x*x for x in k)
def key(x,y):return tuple(v+w for v,w in zip(x,y))
def verify():
    data=json.loads(Path(__file__).with_name("gram.json").read_bytes())
    C,w,L,arm=map(F,(data[k]for k in ['C','w','L','arm']))
    T=data['T']
    assert T==30 and w>0 and L>0 and C>0 and 0<arm<=1
    entries=iter(map(F,data['entries']))
    norm=F()
    modes=[k for k in it.product(range(-3,4),repeat=3) if energy(k)<=81]
    nz=list(range(123))
    assert len(modes)==123 and modes[61]==(0,0,0)
    ids={k:j for j,k in enumerate(modes)}
    transforms=[]
    for p in it.permutations([0,1,2]):
        for s in it.product([-1,1],repeat=3):
            transforms.append([ids[tuple(s[j]*k[p[j]] for j in range(3))]for k in modes])
    assert len(set(map(tuple,transforms)))==48
    ds=defaultdict(list)
    for i in nz:
        for j in range(i,123):
            if i==j==61:continue
            k=key(modes[i],modes[j])
            if k[0]>=0 and k[0]<=k[1]<=k[2]:
                ds[k].append((i,j,1+int(i!=j)))
    full3=Counter();full4=Counter();zero_leg=Counter();covered=set()
    roots=0
    for k in sorted(ds):
        pts=ds[k];K=energy(k);active=0<K<=81
        orbit={key(modes[g[pts[0][0]]],modes[g[pts[0][1]]]) for g in transforms}
        assert not orbit&covered
        covered.update(orbit)
        n=len(pts);dim=n+active
        M=[[0]*dim for j in range(dim)]
        if active:M[-1][-1]=1
        delta=4*w*K/(K+m0)**2
        def U(i,j):return vel(K,energy(modes[i]),energy(modes[j]))
        for e,(i,j,m) in enumerate(pts):
            for r,(u,v,w0) in enumerate(pts[:e+1]):
                a=next(entries)

                M[e][r]=M[r][e]=a
                adjust=lam*delta*arm**2*U(i,j)*U(u,v)/L if active else 0
                c=(4*(T*T*a+adjust)-K*C)*m*w0*len(orbit)*(1+(r!=e))
                for g in transforms:
                    full4[tuple(sorted([g[i],g[j],122-g[u],122-g[v]]))]+=c
            if active:
                a=next(entries)

                M[e][-1]=M[-1][e]=a
                sym=-9*sum(x*y for x,y in zip(modes[i],modes[j]))
                c=(K*(T*a-sym)+arm*delta*(K+m0)*U(i,j))*m*len(orbit)
                norm+=2*m*len(orbit)*delta*(U(i,j)/50)**2/(w*(energy(modes[i])+m0)*(energy(modes[j])+m0))
                for g in transforms:
                    full3[tuple(sorted([g[i],g[j],122-g[ids[k]]]))]+=c
                    if i==61 or j==61:zero_leg[g[ids[k]]]+=c
        s=10**18
        roots+=minors([[(x*s)//1-dim*int(j==i)for j,x in enumerate(row)]for i,row in enumerate(M)])
    assert next(entries,None) is None
    assert covered=={key(i,j)for i in modes for j in modes}
    assert all(v==0 for v in zero_leg.values()) and len(zero_leg)==122
    assert all(v==0 for v in full4.values()) and all(v==0 for v in full3.values())
    return dict(C=str(C),weighted_U=str(norm),representatives=len(ds),momentum_bins=len(covered),positive_pivots=roots,
                zero_leg_coeffs=len(zero_leg),triples=len(full3),quartets=len(full4))
if __name__=='__main__':print(json.dumps(verify(),indent=1))
