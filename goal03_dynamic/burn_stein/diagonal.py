"""The six face diagonals form a tight frame with a common spatial Fourier budget."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from pathlib import Path
import json
assert __debug__
W=[F(n,10000) for n in (6138,6057,6234,7068,8351,9586,10373,15686,20454)]
C=F('30.675')
def verify():
    d=defaultdict(F)
    n=4
    I=range(-n,n+1)
    for i,j,r,v in product(I,repeat=4):
        if i+j+r+v==0:d[(tuple(sorted([i,r])),tuple(sorted([j,v])))]-=W[abs(i+j)]
    for i,j,v in product(I,repeat=3):
        if i+j+v==0:d[((i,),tuple(sorted([j,v])))]-=2*i*j
    for i in I:d[((),(-abs(i),abs(i)))]-=C*i*i
    G=json.loads(Path(__file__).with_name('gram.json').read_text())
    piv=[]
    assert len(G)==2*n+1
    for k,g in enumerate(G):
        L=[(i,k-i) for i in range(k-n,n+1)]
        if 0<k<=n:L.append((None,k))
        M=[list(map(F,row)) for row in g]
        assert len(M)==len(L) and all(len(row)==len(L) for row in M)
        for a,(i,j) in enumerate(L):
            for b,(r,s) in enumerate(L):
                assert M[a][b]==M[b][a]
                h=[x for x in (i,-r if r is not None else None) if x is not None]
                for sign in ((1,-1) if k else (1,)):
                    d[tuple(sorted(sign*x for x in h)),tuple(sorted((sign*j,-sign*s)))]+=M[a][b]
        while M:
            p=M[0][0]
            assert p>0
            piv.append(p)
            M=[[M[i][j]-M[i][0]*M[0][j]/p for j in range(1,len(M))] for i in range(1,len(M))]
    assert not any(d.values())
    def ball(r):
        return [i for i in product(range(-r,r+1),repeat=3) if sum(x*x for x in i)<=r*r]
    def dot(i,j):return sum(x*y for x,y in zip(i,j))
    V=[i for i in ball(2) if dot(i,i)==2]
    assert len(V)==12
    for a,b in product(range(3),repeat=2):assert sum(i[a]*i[b] for i in V)==8*(a==b)
    assert max(abs(dot(i,j)) for i in V for j in ball(3))==4
    price=max(sum(W[abs(dot(i,j))] for i in V)/12 for j in ball(6))
    assert price<=1
    # B^2 <= 27*C/2 ||HD||^2 T
    margin=1-27*C*F('.02')**2
    assert margin==F('.66871')
    return dict(pivots=len(piv),minimum=str(min(piv)),weights=list(map(str,W)),residual=0,coefficients=len(d),
                spatial_price=str(price),constant=str(C),margin=str(margin))
if __name__=='__main__':print(json.dumps(verify(),indent=1))
