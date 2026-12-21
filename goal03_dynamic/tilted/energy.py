"""Recover zero-harmonic coercivity on the same weak stationary generator."""
from fractions import Fraction as F
from math import comb,ceil,factorial
from functools import cache
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/k) for k in ('burn_stein','tilted_noise')]
import transfer as tr
import price_zero as nz
assert __debug__
up=tr.c.up
def cut(x,n=21):
    return F(ceil(x*10**n),10**n)
def text(x,n=21):
    y=ceil(x*10**n)
    return str(y//10**n)+'.'+str(y%10**n).zfill(n)
@cache
def tail(T,t):
    # Chernoff on the 122 real modes of the nonzero Gaussian.
    c=F(1)
    for i,k in tr.c.ball.items():
        u=1-2*t/(k*(k+F('2.974')))
        assert 0<u<1 and t>0 and T>0
        if i>tuple(-x for x in i):c/=u
    v=sum((T*t)**j/factorial(j) for j in range(240))
    # Also separate the first shell, whose exact survival polynomial is quadratic.
    rate=F(9,2)*(9+F('2.974'))
    mean=var=F()
    tilt=F(1)
    first=0
    for i,k in tr.c.ball.items():
        if i<tuple(-x for x in i):continue
        if k==9:
            first+=1
            continue
        d=F(k,2)*(k+F('2.974'))
        mean+=1/(d-rate)
        var+=1/(d-rate)**2
        tilt*=d/(d-rate)
    assert first==3
    bound=tilt*(1+rate*(T-mean)+rate**2*((T-mean)**2+var)/2)
    return cut(min(c/v,bound/sum((T*rate)**j/factorial(j) for j in range(240))),50)
def parameters(beta,T,r,L,eta=F(0)):
    # Enlarge the allowance for the active term by r and keep optional quartic remainder.
    assert r>=1 and beta>0 and T>0 and 0<=eta<1
    h=(1-F('.6138')/r)/2
    alpha=1-F('.33129')*r-beta
    c=1/(1/h+6/(1-eta)+T/beta)
    assert alpha>0 and 4<=L<=25
    return alpha,c
@cache
def column(p,c,L,risk):
    if not c:return F(tr.u.solo[str(p)]['zero'])
    vals=nz.prices(c,L)[p]
    joint=nz.upper(vals['joint_main']**p+nz.bad(p,risk),p)
    off=vals['column_offdiag']
    ans=nz.upper(joint**2+off**2/(F('.9')*F('1.439')**2))
    return min(ans,F(tr.u.solo[str(p)]['zero']))
@cache
def matrix(p,c,L,risk,t):
    assert t>=0
    z=column(p,c,L,risk)
    s=str(p)
    o=min(F(tr.c.sign[s]['op']),F(tr.c.op[s]['op']))
    e=F(tr.u.solo[s]['column_offdiag'])/F('1.439')
    u=up((1/(1+9*t))**(p-2),p)
    w=e*up(u)*(z+o)
    A=[[z*z,w],[w,u*o*o]]
    V=[[1,0],[0,1]]
    for _ in range(p//2):V=tr.u.matmul(A,V)
    return (p-2)*min(up(V[0][0]+V[1][1],p//2),u*o**2+(1-u)*z**2,o**2)
def support(p,alpha,C,a,b,t,x,z,eta=F(0)):
    # A + alpha J + eta/24 S^(1+2/p) <= a(A+CJ)^zeta + b(A+tJ)^zeta + R S^theta.
    # A>=S. Tangent for powers of A uses base A=x^p, J=z*x^p.
    h=F(2,p);g=1-h
    assert x>0 and z>=0
    f=lambda q:up((1+q*z)**(p-2),p)
    v=a*f(C)/(1+C*z)
    w=b*f(t)/(1+t*z)
    k=1-g*(v+w)/x**2
    if k<=0:return
    B=alpha-g*(C*v+t*w)/x**2
    A=k+(1+h)*eta*x*x/24-(1-F(1,p))*tr.R/x
    if min(A,B)<=0:return
    D=h*x**(p-2)*(v*(1+C*z)+w*(1+t*z))+tr.R*x**(p-1)/p+h*eta*x**(p+2)/24
    return cut(D/A,36),cut(D/B,36)
def probe(beta,T,r,L,l,eta=F()):
    risk=tail(T,l)
    al,c=parameters(beta,T,r,L,eta)
    print('alpha',float(al),'c',float(c),'tail',float(risk))
    for p in range(4,16,2):
        a=F(tr.c.sign[str(p)]['HS'])**2
        old=F(tr.c.read('burn_stein/transfer.json')[str(p)]['s'])
        tests=[]
        for j in range(1,120):
            t=F(j,10)
            b=matrix(p,c,L,risk,t)
            x=up(a+b)+tr.R/2
            test=support(p,al,c*L/9,a,b,t,x,F(),eta)
            if test:tests.append((test[0],t,b))
        if tests:
            v,t,b=min(tests)
            print(p,float(old),float(v)**(1/p),float(t),float(b),float(column(p,c,L,risk)))
if __name__=='__main__':
    probe(F('.14'),F('.80'),F('1.1'),F(8),F(50))
