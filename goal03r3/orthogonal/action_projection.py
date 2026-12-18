"""A first-shell Gaussian occupation, with the same 16-step shared predictor."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import passive as M
from passive import iv,R,h,sqrt
from power_window import hyper,prices,rr
import centered as c
from power_tv import price as fee
from math import prod
import sys
@lru_cache(None)
def traces():
    g={x:F(8,5)+9*sum(v*v for v in x) for x in product(range(-3,4),repeat=3) if 0<sum(v*v for v in x)<=9}
    assert len(g)==122
    def action(x,i):
        for s in (1,-1):
            y=tuple(t+s*(j==i) for j,t in enumerate(x))
            if y in g:
                yield y,F(9,100)*sum(u*v for u,v in zip(x,y))/g[y]
    def trace(word):
        total=F(0)
        for x in g:
            weights={x:F(1)}
            for i in word:
                w={}
                for z,a in weights.items():
                    for y,b in action(z,i):w[y]=w.get(y,F(0))+a*b
                weights=w
            total+=weights.get(x,F(0))
        return total
    d=trace((0,0))
    assert trace((0,1))==0
    top=trace((0,0,0,0))
    adj=trace((0,0,1,1))
    cross=trace((0,1,0,1))
    m4=F(8,3)*(12*d*d+48*top)
    joint=4*(4*d*d+32*adj+16*cross)
    return d,top,adj,cross,m4,joint
@lru_cache(None)
def action():
    m,j=traces()[-2:]
    moment=4*(3*m+6*j)
    ratio=F(1,50)*9/F('10.6')
    # f_0 is quadratic in the 122 nonzero normalized real modes.
    raw=moment/(ratio**2*126*128)
    return (4*h*rr(raw)*iv.exp(R('.54'))/R('.61713520')).b
def ingredients(N):
    m2,m4,m6,m8=map(R,('.042764','.007452','.004655','.00587'))
    z=R('.03138')
    a=sqrt(m4/4+m6/24+m8/576)+R('.001375')
    b=sqrt(m6/36+z*z*m2/4)
    return m2,m4,a,b
def overlap(t,m2,m4):
    x=(iv.exp(12*t)-1)/12
    y=(1-iv.exp(-4*t))/4
    return ((x-4*t+3*y)+6*m2*(x-y)+m4*(x+4*t+3*y))/8
def residual(m,N,start,t):
    _,_,a,b=m
    x,y=hyper(t);u,v=hyper(start)
    a0=x-u;b0=y-v
    assert a0>=0 and b0>=a0
    return (sqrt(a0*a*a+b0*b*b)+N*sqrt(b0))**2
def projected(N,verbose=True):
    m=ingredients(N)
    q=m[2]+N
    rows,cost=prices()
    tail=R(0)
    f=R('.564')
    T=R('.225')
    choices=[]
    full=[]
    eps=residual(m,N,R(0),T)
    for (x,_),v in reversed(list(zip(rows,cost))):
        t=rr(x)
        tail+=v
        light=2*sqrt(action()*overlap(t,*m[:2]))
        price=sqrt(light+2*f*tail)+sqrt(f*eps)
        choices.append((price.b,x,light,tail))
        sh,ch=hyper(t)
        core=(sh-1)*(1+q*q)+ch*(sqrt(m[0])+m[3]+N)**2
        err=residual(m,N,t,T)
        total=core+(sqrt(2*tail)+sqrt(err))**2
        full.append((total.b,x))
    rho,x,light,s=min(choices)
    w,split=min(full)
    r=sqrt(q*q+w)
    if verbose:
        print('traces',*map(float,traces()))
        print('action, error',float(action()),float(eps.b))
        print('split, regular first, late, vis radius',float(x),float(light.b),float(s.b),float(rho))
        print('total split, initial and total even radius',float(split),float(q.b),float(r.b))
    return q.b,r.b,rho
def price(even,odd,verbose=True):
    iv.dps=45
    assert fee('2.36',verbose=False)<R('.106401e-6')
    N=M.C.n48(F(even),F(odd),False)
    q,r,rho=projected(N,verbose)
    d=c.moments()
    B,V,l,u=c.price4(R('.93'),R('.075'),d,True)
    a=d['lag']
    assert a>2*u and (1+r*r)*(a-2*u)**2<4*(B+V)
    power=a+r*sqrt(4*(B+V)-(a-2*u)**2)+2*q*sqrt(B-l*l)+2*rho*sqrt(V)
    nu=R('.000748')
    noise=2*nu*(2*d['hi']+(q+r)*sqrt(d['hi']/30))+2*nu**2
    transfer=R('2.36')**2*R('3.26155e-8')
    total=(power+noise+transfer).b
    if verbose:print('power, noise, total',power.b,noise.b,total)
    M.rebase.guard()
    return total
if __name__=='__main__':price(*map(F,sys.argv[1:]))
