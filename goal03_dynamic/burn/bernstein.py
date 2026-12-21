"""Exact certificate for all real trigonometric polynomials of order <=3."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import json
assert __debug__

def verify():
    raw=json.loads(Path(__file__).with_name('gram.json').read_text())
    gram={int(k):[list(map(F,row)) for row in a] for k,a in raw.items()}
    assert sorted(gram)==list(range(7))
    residual=Counter()
    terms=0
    pivots=[]
    for k in range(-6,7):
        pairs=[(i,k-i) for i in range(-3,4) if abs(k-i)<=3]
        d=len(pairs)
        M=gram[abs(k)]
        if k<0:M=[row[::-1] for row in M[::-1]]
        assert len(M)==d and all(len(row)==d for row in M)
        for a,(i,j) in enumerate(pairs):
            for b,(r,s) in enumerate(pairs):
                assert M[a][b]==M[b][a]
                key=tuple(sorted((i,-r)))+tuple(sorted((j,-s)))
                assert sum(key)==0
                residual[key]+=M[a][b]-(46-i*r)
                terms+=1
        P=M
        while P:
            p=P[0][0]
            assert p>0
            pivots.append(p)
            P=[[P[i][j]-P[i][0]*P[0][j]/p for j in range(1,len(P))] for i in range(1,len(P))]
    assert not any(residual.values())
    assert terms==231 and len(pivots)==49
    c=46*3**2*3
    margin=1-2*F('.02')**2*c
    assert margin==F(4,625)>0
    return dict(terms=terms,frequencies=len(residual),pivots=len(pivots),min_pivot=str(min(pivots)),
                directional=46,physical=c,margin=str(margin),residual=0)
if __name__=='__main__':print(json.dumps(verify(),indent=1))
