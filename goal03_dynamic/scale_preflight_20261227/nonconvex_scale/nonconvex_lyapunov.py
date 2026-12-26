"""Rational global radial dissipation and moment certificates at prospective scale geometry."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json
from pathlib import Path
here=Path(__file__).resolve().parent
def sq(x):
    U=10**24;n=isqrt((x*U*U)//1)
    if F(n*n,U*U)<x:n+=1
    return F(n,U)
def moment(c,a,N,p):
    # L V^p with V=||X||². Stationary (p+1)-moment via Holder.
    M=(a+sq(a*a+4*c*(N+2*(p-1))))/(2*c)
    return sq(M)
rows=[]
for R in (3,4,5,6):
    kap=F(R,3);u=kap;g2=F(1,2500)/kap
    N=sum(1 for z in product(range(-R,R+1),repeat=3)if sum(i*i for i in z)<=R*R)
    Kmax=9*R*R;c=u/6-g2*Kmax/8
    assert c>0
    for r in ([F(1)]if R==3 else [F(-6),F(-4),F(-3,2),F(-1,2),F(0)]):
        a=max(F(0),-r);lam=c/8;C=2*N+(2*a+1)**2/(8*c)
        # exponential quartic Lyapunov L exp(lam V²)/(lam exp(lam V²))
        # <= (4N+8)V+4a V²-4(c-4lam)V³. choose integer Q large enough for <= -1/lam all V>=Q
        Q=1
        while (4*N+8)*Q+4*a*Q*Q-4*(c-4*lam)*Q**3>-1/lam or 4*N+8+8*a*Q-12*(c-4*lam)*Q*Q>0:Q+=1
        rows.append(dict(R=R,N=N,kappa=str(kap),rprime=str(r),quartic_dissipation_exact=str(c),quartic_dissipation=float(c),Lyapunov_linear_C_exact=str(C),exp_quartic_lambda=str(lam),exp_drift_negative_for_V_ge=Q,stationary_norm_bounds={str(2*(p+1)):float(moment(c,a,N,p))for p in [1,2,3,5,7]}))
out=dict(scope='exact global radial drift for finite active cutoff, arbitrary negative r; supports invariant existence/all moments and qualitative Harris exponential ergodicity, no quantitative burn rate or KL',rows=rows)
(here/'nonconvex_lyapunov.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
