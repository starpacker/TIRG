"""Finite outer KL sum with no hidden Gaussianity assumption.

Inputs are the retained 03R.3 path bound and the original camera var enclosure.
All asserted inequalities are verified with integer or interval arithmetic.
"""
from math import factorial,comb,ceil
from functools import lru_cache
from mesh import R,check,exp,log,sqrt,V,q
from mpmath import iv
iv.dps=80
d=30
B=161
H=122
beta=130
w=56

@lru_cache(None)
def stirling(n,j):
    if j==0:return int(n==0)
    if n<j:return 0
    return stirling(n-1,j-1)+j*stirling(n-1,j)
def cumulants(n):
    return sum(stirling(n,j)*factorial(j-1) for j in range(1,n+1))
def transfer(H,B,h):
    tau=exp(-R(B))
    k=B-H
    assert k>0
    low=(R(k)/(1-exp(-R(k)))-(1-exp(-R(H))))*h
    hi=(1-exp(-R(H)))*h+2*tau*H+exp(-R(k))
    return low,hi
def derivative(n,B):
    z=B*sqrt(factorial(n))
    for k in range(1,n+1):
        direct=sqrt(factorial(2*k)//(2**k*factorial(k)))
        cross=(2*(B+log(R(2))+k))**(R(k)/2)
        z+=comb(n,k)*cumulants(k)*sqrt(factorial(n-k))*(direct+cross)
    return z
def quadrature(n,h,B,d):
    assert n>=2
    A=2*iv.pi**2/h**2
    S=1+2*exp(-A)/(1-exp(-3*A))
    # Upper Riemann sum bound for zeta.
    z=1+R(1)/(n-1)
    cost=2*d*z*(h/(2*iv.pi))**n*derivative(n,B)*S**(d-1)
    return cost,S
def clean():
    u=beta-log(15/R('.113'))
    return exp(-R('51.794'))+exp(-(sqrt(u)-sqrt(14))**2)+R('1.1e-72')
def finite(h,S):
    # Truncate direct observed coordinates. No independence of the hidden readouts is used.
    ns=[]
    count=1
    for v,p in zip(V,q):
        r=(sqrt(2*beta/(v*p))+sqrt(2*w))/h
        j=ceil(float(r.b))
        assert j-1<r<j
        ns.append(j)
        count*=(2*j+1)**10
    dx=B*S**d*(clean()+15*w*exp(R(1-w)))
    return ns,count,dx
def budget(n,h):
    step=h
    h=R(h)
    chi=R('1.735e-16')+(1+exp(R(H)))*R('1.1e-72')
    assert chi<R('1.737e-16')
    low,hi=transfer(H,B,chi)
    assert low<R('6.61e-15') and hi<R('1.86e-16')
    quadr,S=quadrature(n,h,B,d)
    ns,count,tail=finite(h,S)
    assert tail<R('2e-19')
    down=low+quadr+tail+R('1.1e-19')
    up=hi+quadr+tail+R('1.8e-16')
    WR=sum(k*log(1+(down+up)/v) for v,k in [(R('1.617033e-8'),1),(R('2.1169334223e-5'),2)])
    print('n,h',n,step,'soft upper J-T,T-J',float(hi.b),float(low.b))
    print('coordinate alias price total, finite tail',float(quadr.b),float(tail.b))
    print('sum-minus, sum-plus, W cap if exact nodes',float(down.b),float(up.b),float(WR.b))
    print('per leg half-indices',ns,'count, log10',count,float((log(R(count))/log(R(10))).b))
    return quadr,down,up,WR,count

if __name__=='__main__':
    check()
    print('proof settings',d,H,B,beta,w,'clean tail',float(clean().b))
    for n,h in ((42,'.005'),(40,'.006'),(30,'.0075'),(27,'.008'),(24,'.009'),(24,'.0097')):
        dx,down,up,cap,N=budget(n,h)
        if h=='.009':
            assert max(down,up)<R('4.248e-10') and cap<R('.05129') and N>2385*10**135
        if h=='.005':
            assert down<R('6.61e-15') and up<R('3.71e-16') and cap<R('4.32e-7')
