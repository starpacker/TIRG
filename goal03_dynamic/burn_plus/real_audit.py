"""Real monomials and principal minors, independent of the field and Schur code."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,permutations,product
from math import comb,factorial,lcm
from pathlib import Path
import json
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
    p=defaultdict(Q)
    q=defaultdict(Q)
    for i,j,r,s in product(range(7),repeat=4):
        a=times(basis(i),basis(j))
        b=times(basis(r),basis(s))
        p[tuple(sorted((i,j)))+tuple(sorted((r,s)))]+=average(times(a,b))
    for i,r,s in product(range(7),repeat=3):
        f=times(basis(i,True),times(basis(r),basis(s,True)))
        p[(i,)+tuple(sorted((r,s)))]-=2*average(f)
    for r,s in product(range(7),repeat=2):
        f=average(times(basis(r,True),basis(s,True)))
        k=tuple(sorted((r,s)))
        p[k]+=Q(54,5)*f
        q[k]+=Q(24,5)*f
    return p,q
def phases(i):
    if i is None:return [(None,0)]
    if not i:return [(0,0)]
    return [(abs(i)*2-1,0),(abs(i)*2,3 if i>0 else 1)]
def minors(A):
    D=lcm(*(x.denominator for row in A for z in row for x in z))
    B=[[(int(x*D),int(y*D))for x,y in row]for row in A]
    n=len(B)
    zeros=0
    count=0
    for s in range(1,n+1):
        for I in combinations(range(n),s):
            a=b=0
            for J in permutations(I):
                u=(-1)**sum(v>w for j,v in enumerate(J) for w in J[j+1:])
                v=0
                for i,j in zip(I,J):
                    x,y=B[i][j]
                    u,v=u*x+6*v*y,u*y+v*x
                a+=u
                b+=v
            if b>=0:assert a>=0 or 6*b*b>a*a
            else:assert a>0 and a*a>6*b*b
            count+=1
            zeros+=not (a or b)
    return count,zeros
def check():
    data=json.loads(Path(__file__).with_name('gram.json').read_text())
    p,q=polynomial()
    assert len(p)==784+196+28
    checks=[]
    for k in range(7):
        M=[[tuple(map(Q,z)) for z in row]for row in data[str(k)]]
        L=[(j,k-j)for j in range(k-3,4)]
        if k in (1,2,3):L.append((None,k))
        assert len(M)==len(L) and all(len(row)==len(M) for row in M)
        checks.append(minors(M))
        for i,(u,v) in enumerate(L):
            for j,(w,x) in enumerate(L):
                assert M[i][j]==M[j][i]
                for (a,r),(b,s),(c,t),(d,h) in product(phases(u),phases(w),phases(v),phases(x)):
                    key=tuple(sorted(y for y in [a,b] if y is not None))+tuple(sorted((c,d)))
                    z=[1,0,-1,0][(r-s+t-h)%4]*(2 if k else 1)
                    p[key]-=z*M[i][j][0]
                    q[key]-=z*M[i][j][1]
    assert not any(p.values()) and not any(q.values())
    return dict(real_coefficients=len(p),principal_minors=sum(a for a,b in checks),zeros=[b for a,b in checks],residual=0)
if __name__=='__main__':print(json.dumps(check(),indent=1))
