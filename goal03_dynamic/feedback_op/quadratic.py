"""Conjugate-pair reallocation for U(W,W) on the original Stein coupling."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'feedback'))
from flow_moments import *
orders=(4,6,8,10,12)
def orbit(i):return tuple(sorted(map(abs,i)))
shell=sorted({orbit(i) for i in N})
def lower(x,p):
    a=int(up(x,p)*10**12)
    while F(a,10**12)**p>x:a-=1
    assert a>0
    return F(a,10**12)

def one(p):
    rows={k:Counter() for k in shell}
    # Output k != 0. Use d(i,j)=(K_i K_j)^(1/p) and split the
    # conjugate pair i,j versus i,-j with a Collatz vector.
    for k in shell:
        for i,j in pairs[k]:
            if o in (i,j):continue
            a=abs(U(i,j))
            den=2*lower(K(i)*K(j),p)
            rows[k][k]+=a*a/den
            h=add(i,neg(j))
            if h in N:rows[k][orbit(h)]+=a*abs(U(i,neg(j)))/den
    # Integer upper matrix, diagonal rescaling only.
    d=10**16
    table={k:{a:ceil(v*d) for a,v in row.items()} for k,row in rows.items()}
    x={k:1 for k in shell}
    for _ in range(44):
        y={k:sum(b*x[t] for t,b in row.items()) for k,row in table.items()}
        assert min(y.values())>0
        x={k:ceil(F(y[k]*d,max(y.values()))) for k in shell}
    beta=max(F(sum(b*x[t] for t,b in row.items()),x[k]*d) for k,row in table.items())
    # Output k=0 is a diagonal form and includes no uniform input.
    alpha=max(abs(U(i,neg(i)))/lower(K(i),p) for i in N)
    zero=2*max(abs(U(o,i)) for i in N)*mixed_du(0,p)
    w=up(B[2*p],p)
    cost=up(alpha**2+beta)*w+zero
    return dict(upper=show(cost),offdiag2=show(beta),diag=show(alpha),mixed=show(zero),
                Troot=show(w),vector=list(x.values()))
def run():
    assert U(o,o)==0
    return dict(orbit=shell,price={p:one(p) for p in orders})
if __name__=='__main__':print(json.dumps(run(),indent=1))
