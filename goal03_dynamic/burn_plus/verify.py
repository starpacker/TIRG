"""Sharp trilinear inequality for two arbitrary real trigonometric polynomials."""
from collections import defaultdict
from pathlib import Path
from itertools import product
import json
from field6 import E,F,C,X
assert __debug__

def zeroing(P):
    rank=0
    while P:
        for i,row in enumerate(P):assert all(x==P[j][i] for j,x in enumerate(row))
        if not any(P[i][i] for i in range(len(P))):
            assert not any(any(row) for row in P)
            break
        h=next(i for i in range(len(P)) if P[i][i])
        assert P[h][h]>0
        ix=[i for i in range(len(P)) if i!=h]
        P=[[P[i][j]-P[i][h]*P[h][j]/P[h][h] for j in ix] for i in ix]
        rank+=1
    return rank

def mon(h,d):
    return tuple(sorted(i for i in h if i is not None)),tuple(sorted(d))
def verify():
    f=range(-3,4)
    residual=defaultdict(E)
    # Negative of original polynomial, assembled from the actual derivatives.
    for i,j,u,v in product(f,repeat=4):
        if i+j+u+v==0:residual[mon([i,u],[j,v])]-=1
    for i,j,v in product(f,repeat=3):
        if i+j+v==0:residual[mon([i],[j,v])]-=2*i*j
    for i in f:residual[mon([],[-i,i])]-=C*i*i
    data=json.loads(Path(__file__).with_name('gram.json').read_text())
    ranks=[]
    for k in range(-6,7):
        rows=[(i,abs(k)-i) for i in f if abs(k)-i in f]
        if 0<abs(k)<=3:rows.append((None,abs(k)))
        M=[[E(*x) for x in row] for row in data[str(abs(k))]]
        assert len(rows)==len(M) and all(len(row)==len(M) for row in M)
        ranks.append(zeroing(M))
        sg=1 if k>=0 else -1
        for a,(i,j) in enumerate(rows):
            for b,(r,s) in enumerate(rows):
                h=[None if i is None else sg*i,None if r is None else -sg*r]
                d=[sg*j,-sg*s]
                key=mon(h,d)
                assert sum(key[0])+sum(key[1])==0
                residual[key]+=M[a][b]
    assert not any(residual.values())
    assert ranks[6:]==[6,7,6,4,3,2,0]
    # Equality case.  D=m+cos(3t), H=A+(C/m)cos(3t), m^2=X.
    A=-C/(X+F(1,2))
    assert X>0 and C>0
    h2d2=A*A*(X+F(1,2))+2*A*C+C*C/X*(X/2+F(3,8))
    assert h2d2==C*F(9,2)
    assert C>F('22.557550765') and E('22.557550766')>C
    margin=1-2*F('.02')**2*27*C
    assert margin>F('.51275')
    counts=[sum(len(key[0])==j for key in residual) for j in (0,1,2)]
    return dict(optimum=C.as_pair(),m_squared=X.as_pair(),ranks=ranks[6:],polynomial_coefficients=counts,
                margin=margin.as_pair(),residual=0)
if __name__=='__main__':print(json.dumps(verify(),indent=1))
