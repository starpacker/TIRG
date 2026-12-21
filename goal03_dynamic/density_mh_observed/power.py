"""Exact passive-martingale bound on the observable triangle in the log-mean lift."""
from pathlib import Path
from fractions import Fraction as F
from math import prod,factorial as fac,ceil,isqrt
from itertools import product
from collections import Counter
import sys,json
folder=Path(__file__).resolve().parent
here=folder.parent.parent
tiny=10**32
def root(v,up=True):
    assert v>=0
    m=isqrt(int(v*tiny*tiny))
    return F(m+int(up and m*m<v*tiny*tiny),tiny)
def fmt(x,up=True):
    k=10**20
    m=ceil(x*k) if up else x*k//1
    return ('-'if m<0 else '')+str(abs(m)//k)+'.'+str(abs(m)%k).zfill(20)
def exp1(v):
    # v in [0,1]
    assert 0<=v<=1
    return sum(v**i/fac(i) for i in range(22))+2*v**22/fac(22)
modes={k:1+9*sum(t*t for t in k)for k in product(range(-3,4),repeat=3)if sum(t*t for t in k)<=9}
a=((1,0,0),(1,1,0),(-2,-1,0))
Q=tuple(modes[k]for k in a)
tau=sum(F(1,t) for t in modes.values())
other=lambda i:((i+1)%3,(i+2)%3)
c=tuple(F(-18,50)*sum(x*y for x,y in zip(a[i-1],a[(i+1)%3]))for i in range(3))
def add(i,j):return tuple(x+y for x,y in zip(i,j))
def neg(k):return tuple(-i for i in k)
def identify():
    # ordered output -i, input p+q=-i. The endpoint slot is +i.
    visible=set(a)|set(map(neg,a))
    rows=Counter();counts=Counter();sectors=Counter()
    for i in modes:
        for p in modes:
            q=neg(add(p,i))
            if q not in modes:continue
            coeff=-9*sum(x*y for x,y in zip(p,q))
            if not coeff:continue
            even=True
            index=Counter()
            for t in (i,p,q):
                if t not in visible:
                    index[min(t,neg(t))]+=1 if t<=neg(t) else -1
            odd=[k for k,v in index.items()if v%2]
            even=not odd
            counts[len(odd)]+=1
            if odd:sectors[max(odd,key=lambda k:(modes[k],k))]+=1
            if even:
                assert set((i,p,q)) in (set(a),set(map(neg,a)))
                rows[i]+=F(coeff,50)
    assert len(rows)==6 and all(rows[p]==rows[neg(p)]==c[i] for i,p in enumerate(a))
    return {str(k):v for k,v in sorted(counts.items())},len(sectors)
def mul(P,R):
    W=Counter()
    for H,x in P.items():
        for G,y in R.items():W[add(H,G)]+=x*y
    return W
def avg(P):
    t=sum(F(2,Q[i])for i in range(3))
    factor=exp1(t*(tau-t)/4+t**2/8)
    return factor*sum(x*prod(F(fac(j),q**j)for j,q in zip(H,Q))for H,x in P.items())
def moments():
    S=Counter()
    B=Counter()
    for i,u in enumerate(c):
        S[tuple(int(t!=i)for t in range(3))]+=2*u*u
        for j in other(i):B[tuple(int(t==j)for t in range(3))]+=2*u*u
    C=4*sum(x*x for x in c)
    s=sum(2*x*x/(Q[i-1]*Q[(i+1)%3])for i,x in enumerate(c))
    s2=avg(mul(S,S))
    s4=avg(mul(mul(S,S),mul(S,S)))
    M=max(Q)
    m2=root(3)*tau
    m4=root(root(105))*tau
    scalar2=M*s+3*m2*root(s2)+4*sum(max(c[i-1]*c[(i+1)%3],F())/Q[i] for i in range(3))
    BS=mul(B,S)
    u2=2*(M*avg(BS)+3*m2*root(avg(mul(BS,BS)))+3*avg(mul(B,B))+2*C*s)
    scalar4sq=3*(M*root(s2)+3*m4*root(root(s4))+root(u2))
    h=F(1,1000)
    v=2*h*s+h*h*scalar2
    u=12*h*h*s2+12*h**3*root(s2)*scalar4sq+h**4*scalar4sq**2
    n=16
    passive2=n*v
    passive4=(8*(3+2*root(2))**3)*u
    r=F('.109208279');delta=F('4.72e-12')
    assert passive2**2*(1+r*r)<=passive4
    cap=F(256)
    price=passive2+r*root(passive4-passive2**2)+delta*cap**2
    bad=passive4/cap**4+r*root(passive4)/cap**2+delta
    fee=123*bad+F('1.8e-16')
    return dict(tau=tau,force2=s,force4=s2,scalar2=scalar2,scalar4sq=scalar4sq,
        one_second=v,one_fourth=u,passive2=passive2,passive4=passive4,
        cap=cap,bad=bad,fee=fee,active_restricted=price,visible_norm=root(price),visible_half=price/2)
def result():
    counts,n=identify()
    z=moments()
    prior=F(json.loads((here/'goal03r4_next/fifth_bounds.json').read_bytes())['joint']['channels']['B']['I'][1])
    targets={str(k):fmt(root(2*(prior/k-z["fee"]),False)-z['visible_norm'],False)for k in (1,2,5,10,20)}
    return dict(hidden_odd_labels=counts,channels=n,coefficients=list(map(str,c)),power={k:fmt(v)for k,v in z.items()},prior=fmt(prior),remaining_norm_for_factor=targets)
if __name__=='__main__':
    data=result()
    print(json.dumps(data,indent=1))
    f=folder/'checked.json'
    if '--write'in sys.argv:
        with f.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(f.read_bytes())==data
