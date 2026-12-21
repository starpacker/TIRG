"""Independent real-coordinate audit, with no imports from the proposal or complex checker."""
import json
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations,product
from math import comb,factorial,lcm
from pathlib import Path
assert __debug__

# Real coordinates are 1, 2 cos(t), 2 sin(t), ..., 2 sin(3t).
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
    out=defaultdict(Q)
    for i,j,p,q in product(range(7),repeat=4):
        a=times(basis(i),basis(j))
        g=times(basis(i,True),basis(j,True))
        b=times(basis(p),basis(q))
        key=tuple(sorted((i,j)))+tuple(sorted((p,q)))
        out[key]+=46*average(times(a,b))-average(times(g,b))
    return out
def phases(i):
    # key, exponent of the imaginary unit
    if not i:return [(0,0)]
    return [(abs(i)*2-1,0),(abs(i)*2,3 if i>0 else 1)]
def determinant(M):
    n=len(M)
    d=lcm(*(x.denominator for row in M for x in row))
    A=[[int(x*d) for x in row] for row in M]
    det=0
    for p in permutations(range(n)):
        v=(-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
        for i,j in enumerate(p):v*=A[i][j]
        det+=v
    return Q(det,d**n)
def check():
    data=json.loads(Path(__file__).with_name('gram.json').read_text())
    balances=polynomial()
    assert len(balances)==784
    leading=[]
    for k in range(7):
        # Only nonnegative output harmonics, taking twice the real part if k != 0.
        M=[list(map(Q,row)) for row in data[str(k)]]
        dim=7-k
        assert len(M)==dim and all(len(row)==dim for row in M)
        for n in range(1,dim+1):
            det=determinant([row[:n] for row in M[:n]])
            assert det>0
            leading.append(det)
        for i,j in product(range(dim),repeat=2):
            assert M[i][j]==M[j][i]
            terms=[phases(i-3+k),phases(j-3+k),phases(3-i),phases(3-j)]
            for (a,r),(b,s),(c,u),(d,v) in product(*terms):
                key=tuple(sorted((a,b)))+tuple(sorted((c,d)))
                balances[key]-=M[i][j]*[1,0,-1,0][(r-s+u-v)%4]*(2 if k else 1)
    assert not any(balances.values())
    # Unit real Fourier coordinates use sqrt(2) rather than 2 at nonzero frequencies.
    # A diagonal change of variables preserves this polynomial identity and its sign.
    return dict(real_coefficients=len(balances),leading_minors=len(leading),min_minor=str(min(leading)),residual=0)
if __name__=='__main__':print(json.dumps(check(),indent=1))
