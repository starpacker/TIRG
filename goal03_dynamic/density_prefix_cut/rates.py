"""Posterior curvature threshold with clipped rearrangement and rational heat bound."""
from fractions import Fraction as F
from math import comb,isqrt,factorial
from pathlib import Path
import json
here=Path(__file__).resolve().parent
def fmt(x,d=18):
    a=-((-x*10**d)//1)
    return f'{a//10**d}.{a%10**d:0{d}d}'
def ur(x):
    n=10**24
    a=isqrt(int(n*n*x))
    return F(a+(a*a<x*n*n),n)
def gauss():
    def approx(k,n):
        return sum(F((-1)**j,k**(2*j+1)*(2*j+1))for j in range(n+1))
    lo,hi=[4*(approx(2,n)+approx(3,n))for n in (29,30)]
    psi1=F('.39894228040');psi2=F('.39894228041')
    assert 2*hi*psi1**2<1<2*lo*psi2**2
    return psi1,psi2
def baseline(a,L,T):
    if L==0:return F()
    m=L*T/2
    assert 0<m<1
    w=m/(1-m)
    b=a/w
    A=1-2*b-b*b
    r=ur(b); l=max(F(),r-F(1,10**24))
    p,q=gauss()
    def term(j):
        return (-b/2)**j/factorial(j)
    top=sum(term(j)for j in range(41))
    trunc=sum(term(j)/(2*j+1)for j in range(40+(A<=0)))
    assert trunc>0
    C=A/2-A*(q*r if A<=0 else p*l)*trunc+(1+b)*q*r*top
    assert C>0
    return L*w*ur(1/(1-m))*C
def bernstein(coeff,edge,n=2048):
    # Minimum degree-four Bernstein coefficient over n subintervals of [0,edge].
    minimum=F(10**6)
    for i in range(n):
        p=[sum(coeff[k]*edge**k*comb(k,j)*F(i**(k-j),n**k)for k in range(j,5))for j in range(5)]
        b=[sum(p[j]*F(comb(k,j),comb(4,j))for j in range(k+1))for k in range(5)]
        minimum=min(minimum,*b)
    assert minimum>0
    return minimum-F(1,10**18)
def static(L,M,y,d,C):
    def load(name):
        return json.loads((here.parent/'density_prefix'/name).read_bytes())
    m=F(load('flux.json')['mean'])
    t=load('tail.json')
    c=F(t['T'])/4
    e=1+c*M
    assert y>e>=2*c*(M+L) and C>=0
    A=y*e/(y-e)
    high=C+M+(1-c*M)*L-A*m-A*A/(4*d)
    assert high>0
    # h=c u. Test (y-2h)^2(C+cL^2+h^2/c) - 2yh(y-2h)m - y^2h^2/d
    D=C+c*L*L
    coeff=[D*y*y,-4*D*y-2*y*y*m,4*D+y*y/c+4*y*m-y*y/d,-4*y/c,4/c]
    low=bernstein(coeff,c*(M+L))
    rate=y*F(t['tau2'])+d*F(t['delta'])+C
    return dict(ell=fmt(L),M=fmt(M),lam=fmt(y),d=fmt(d),C=fmt(C),
                high_margin_lower=fmt(high-F(1,10**18)),bernstein_lower=fmt(low),rate=fmt(rate))
def calc():
    t=F('.016')
    specs=[static(F(),81,F('2.6'),F('.0233'),F('.00545')),
           static(F('1.17'),81,F('2.6'),F('.02305'),F())]
    rates={}
    for i in [*range(31),50,100]:
        a=F(i,1000)
        v=specs[int(i>0)]
        rates[fmt(a,3)]=fmt(F(v['rate'])+baseline(a,F(v['ell']),t))
    return dict(T=fmt(t),specs=specs,rates=rates)
if __name__=='__main__':
    v=calc();print(json.dumps(v,indent=1))
    file=here/'checked.json'
    if file.exists():assert v==json.loads(file.read_bytes())
