"""Rational outward comparison preparation burn bias for true physical active witnesses.
Talagrand W2 and mode-specific observable estimate; no time discretization or KL endpoint.
"""
from fractions import Fraction as F
from math import factorial as fac,comb
from itertools import product
import json
from pathlib import Path
U=10**24
def ceil(x):return -(-x.numerator//x.denominator)
def root(x,n):
    if not x:return F()
    a=ceil(x*U**n);lo=0;hi=1
    while hi**n<a:hi*=2
    while hi-lo>1:
        m=(hi+lo)//2
        if m**n>=a:hi=m
        else:lo=m
    return F(hi,U)
def exp_upper(x,N=100):
    sm=sum(x**k/F(fac(k))for k in range(N+1));first=x**(N+1)/fac(N+1)
    assert x<N+2
    return sm+first/(1-x/F(N+2))
elo=sum(F(1,fac(k))for k in range(35))
K=[9*sum(i*i for i in z)for z in product(range(-3,4),repeat=3)if sum(i*i for i in z)<=9]
q=F('2.974');b=F('.824');sigma=F('.4251917227372341')
def moment(b0,pmax=20):
    v=[1/(q+k)for k in K];a=1/q
    cum=[F()]+[2**(j-1)*fac(j-1)*sum(x**j for x in v)+fac(j)*b0*b0*(2*a)**(j-1)for j in range(1,pmax+1)]
    m=[F(1)]
    for j in range(1,pmax+1):m.append(sum(comb(j-1,k-1)*cum[k]*m[j-k]for k in range(1,j+1)))
    return m
ga=moment(b);center=moment(F())
Zmu=1+sigma*sigma;Znu=F('1.156698114261')
Dkl=F('.000122430')
# Talagrand anisotropic L=.996 I + .610 K: Euclidean squared W2 <=2D/.996.
D2= root(2*Dkl/F('.996'),2)
def M(p):return root(Zmu*ga[p],2*p)
def N(p,near):return root(Znu*ga[p],2*p)if near else root(center[p],2*p)
def d(p,near):
    if near and p==2:return D2
    return M(p)+N(p,near)
def h0(p,near):
    # mass transport start H=-Q^-1 Y/2 - sign b/Q0 e0; near ν3 exact weighted law
    return root(Znu*center[p],2*p)/(2*q)+b/q if near else F()
def mode(p,k):
    # Nonzero Fourier mode is proper complex, no centering shift. Gaussian moment E|Z|^(2p)=p!/q^p.
    return root(Zmu*F(fac(p))/(q+k)**p,2*p)
Cg=F(1,25)*root(F(sum(K)*max(K)),2)
def value(ks,S,near):
    r=len(ks);e=1/elo**S;Dx=d(2,near)*e;p=2*(r-1)
    A=[mode(p,k)+d(p,near)*e for k in ks]
    return 2*Dx*sum(prod(A[:i]+A[i+1:])for i in range(r))
def prod(x):
    r=F(1)
    for a in x:r*=a
    return r
def derivative(ks,S,near):
    r=len(ks);e=1/elo**S;D=d(2,near);D0=M(2)+h0(2,near)
    res=F()
    for i in range(r):
        rest=ks[:i]+ks[i+1:]
        m2=prod([mode(2*(r-1),k)for k in rest])
        # pathwise tangent error initial tangent term
        ini=e*D0*m2
        # state-mismatch forcing in exact tangent ODE, one δX0 L2, all remaining factors at high p
        p=2*(r+1)
        Y=M(p)+d(p,near) # uniform
        H=h0(p,near)+M(p)+d(p,near)/elo # sup t e^-t
        force=D*e*S*(m2+(Cg+123*(M(p)+Y))*H*prod([mode(p,k)for k in rest]))
        # H at film time times telescoping product difference; one δX0 L2, r-1 other factors
        # movie time within .016: use S+.016 overbound polynomial + S exponent.
        Hm=h0(2*(r-1),near)*e+M(2*(r-1))+d(2*(r-1),near)*(S+F('.016'))*e
        A=[mode(2*(r-1),k)+d(2*(r-1),near)*e for k in rest]
        rem=D*e*Hm*sum(prod(A[:j]+A[j+1:])for j in range(len(rest)))
        res+=ini+force+rem
    # forcing integral at S+.016. S used above, add .016 explicitly, conservatively ratio at S=0.
    # recompute force scaling by replacing S with S+.016 for all forcing except no harm scale uniform:
    if S>0:res*=(S+F('.016'))/S
    else:
        p=2*(r+1);Y=M(p)+d(p,near);H=h0(p,near)+M(p)+d(p,near)/elo
        res+=D*F('.016')*sum(prod([mode(2*(r-1),k)for k in ks[:i]+ks[i+1:]])+(Cg+123*(M(p)+Y))*H*prod([mode(p,k)for k in ks[:i]+ks[i+1:]])for i in range(r))
    return 2*res
rows=[]
# A original resonance k_a=9, d=18 twice, c=45; B weighted triangle k=9,18,45
Bcoef=F('1.23')*exp_upper(F('.324'))
for S in [0,2,4,6,8,10,12,16,20,24,28,30,32,36,40]:
    row={'burn':S}
    for name,near in [('Gaussian',False),('nu3',True)]:
        row[name]={'A_value':float(value([9,18,18,45],S,near)),'A_mass_derivative':float(derivative([9,18,18,45],S,near)),'B_value':float(Bcoef*value([9,18,45],S,near)),'B_mass_derivative':float(Bcoef*derivative([9,18,45],S,near))}
    rows.append(row)
# reciprocal randomized series exact arithmetic.
L=F('.999999999999999975373');U2=F('1.156698114260690017029');C=F(6,5);r=F(1,2)
m=1-L/C;s=1-2*L/C+U2/C**2
R2=(1+m)/(1-m)/(1-s/r)/C**2
out=dict(scope='strict analytic original active physical near-preparation burn-only bias under ideal ν3 init from Talagrand coupling; no likelihood/step/Monte Carlo certificate. Passive control not included.',W2_upper_exact=str(D2),W2_upper=float(D2),Gaussian_D2=float(d(2,False)),normalizer={'c':str(C),'survival':str(r),'factor_second_upper':str(s),'inverse_second_upper':str(R2),'inverse_second_approx':float(R2),'expected_terms':1},rows=rows)
Path('near_prep_bound.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
