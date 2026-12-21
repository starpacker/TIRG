"""Comparison potential, hidden convexity obstruction, and stabilized Fisher transfer."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json,sys,math
from mpmath import iv
from mpmath.libmp import to_rational
iv.dps=55
R=iv.mpf
here=Path(__file__).resolve().parent
def rr(x):
    x=F(x)
    return R(x.numerator)/x.denominator
def out(x,d=21,sgn=1):
    if isinstance(x,(F,int)): x=rr(x)
    f=F(*to_rational(x._mpi_[int(sgn==1)]))
    n=sgn*math.ceil(sgn*f*10**d)
    return ('-' if n<0 else '')+f'{abs(n)//10**d}.{abs(n)%10**d:0{d}d}'
O=(0,0,0)
m=F('2.974')
b=F('.824')
K={v:9*sum(x*x for x in v) for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9}
assert len(K)==123
def sub(u,v):return tuple(a-z for a,z in zip(u,v))
def add(u,v):return tuple(a+z for a,z in zip(u,v))
@lru_cache(None)
def shell(a,i,j):
    V=a+i+j
    return (m*V+V**2-2*(a*a+i*i+j*j))/(100*(V+3*m))
def g(a,i,j):return shell(K[a],K[i],K[j])
J={i:g(O,i,i) for i in K}
E={i:K[i]+2*b*J[i]-8*J[i]**2 for i in K}
def label(v):return tuple(sorted(map(abs,v)))
def kernel():
    checks=0
    for i,z in K.items():
        for j,w in K.items():
            a=add(i,j)
            if a not in K:continue
            k=K[a]
            N=(z-k)*(z+m)+(w-k)*(w+m)
            c=F(z+w-k,100)-N/(50*(z+w+k+3*m))
            dot=sum(u*v for u,v in zip(i,j))
            assert c==g(a,i,j) and c>=0
            assert 100*c*(z+w+k+3*m)==m*(z+w+k)+4*(z*w-81*dot**2)
            checks+=1
    assert checks==7009
    return sum((F(K[i],50)-J[i])/(K[i]+m) for i in K)
def block():
    c0=2*max(J[i]/E[i] for i in K if i!=O)
    assert min(E[i] for i in K if i!=O)>9 and max(E.values())<82
    t={}
    for a in K:
        if a==O:continue
        s=0
        for i in K:
            j=sub(a,i)
            if i==O or j==O or j not in K:continue
            s+=4*(g(a,i,j)-J[i]-J[j])**2/(E[i]*E[j])
        assert t.setdefault(label(a),s)==s
    D=max(t.values())+40*c0*c0
    assert D<F('.112113')**2
    return dict(zero=out(c0),shell={str(i):out(iv.sqrt(rr(s)))for i,s in sorted(t.items())},
                combined=out(iv.sqrt(rr(D))))
def failure():
    # Even real cosine coefficients with z parity separating X and hidden h.
    A={(0,0,1):31610,(0,1,1):23486,(0,2,1):8151,(1,1,1):17449,
       (1,2,1):6054,(2,2,1):2097,(0,0,3):1}
    B={(0,0,0):-1560698,(0,1,0):1092943,(0,2,0):-362192,(0,3,0):6380,
       (1,1,0):-756013,(1,2,0):243271,(2,2,0):-77092,(0,0,2):305649,
       (0,1,2):-194217,(0,2,2):41714,(1,1,2):119583,(1,2,2):-21864}
    sort=lambda i:tuple(sorted(map(abs,i[:2])))+(abs(i[2]),)
    h={i:F(A.get(sort(i),0),100000) for i in K}
    X={i:F(B.get(sort(i),0),1000) for i in K}
    assert all(not h[i] for i in K if i[2]==0)
    assert all(X[i]==X[sub(O,i)] and h[i]==h[sub(O,i)] for i in K)
    n=sum(v*v for v in h.values())
    mass=sum((K[i]+1+2*b*J[i])*h[i]**2 for i in K)
    U=Counter()
    V=0
    for i in K:
        for j in K:
            a=add(i,j)
            U[a]+=X[i]*h[j]
            if a in K:V+=2*g(a,i,j)*X[a]*h[i]*h[j]
    quartic=sum(t*t for t in U.values())/2
    curv=(mass+quartic-V)/n
    assert curv<0
    return dict(h2=out(n),X2=out(sum(x*x for x in X.values())),base=out(mass),
                cubic_credit_lower=out(V,sgn=-1),quartic=out(quartic),curvature_upper=out(curv))
def trace(t):
    # E_gamma exp(t s^2).
    t=rr(t)
    x=t*rr(b)**2/40/(1-t/(20*rr(m)))
    for i,k in K.items():
        w=2*t/((40 if i==O else 1)*(k+rr(m)))
        assert w<1
        x-=iv.log(1-w)/2
    return x
def tail():
    def earlier(name):
        return json.loads((here.parent/name).read_bytes())
    mass=earlier('density_mark_center/mass_checked.json')
    assert F(mass['sigma2'])<=F('.1807880010842570')
    Z=1+R('.1807880010842570')
    logM=trace(5)
    # L2(mu) from L4(gamma), s^8 exp(-5s^2) decreasing for s>=8.
    penalty=R('10.25')*64*iv.exp((iv.log(Z)+logM-320)/4)
    A=R(earlier('density_hodge_product/checked.json')['Q'])
    P=R(earlier('density_hodge_second/checked.json')['P']['L2'])
    I=(P+A+penalty)**2
    return dict(logMGF=out(logM),penalty=out(penalty,42),T=out(P+A),fisher=out(I),kl=out(I/2))
def certificate():
    alpha=kernel()
    return dict(alpha=[out(alpha,sgn=-1),out(alpha)],obstruction=failure(),
                bound=block(),stabilized=tail())
if __name__=='__main__':
    assert __debug__
    obj=certificate()
    print(json.dumps(obj,indent=2))
    p=here/'strong.json'
    if sys.argv[1:]==['--write']:
        with p.open('x',encoding='ascii') as f:json.dump(obj,f,indent=2);f.write('\n')
    else:assert obj==json.loads(p.read_bytes())
