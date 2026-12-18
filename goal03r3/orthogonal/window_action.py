"""Mild projected-occupation refinement. All moment comparisons are for the passive reference."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from action_projection import M,F,R,iv,h,sqrt,prices,rr,hyper,c,fee,traces,ingredients,action
from functools import lru_cache
from math import comb

def polynomial(theta):
    # e0=1+theta*(u^2−m_2/2)/2, o0=u, m_2 is an upper bound.
    m=[R(1),R('.042764'),R('.007452'),R('.004655'),R('.00587')]
    z=1-theta*m[1]/4
    y=theta/2
    def moment(i,j):
        return sum(comb(i,k)*z**(i-k)*y**k*m[j+k] for k in range(i+1))
    return moment(4,0),moment(2,1),m[2]
def fourth(t,m,odd=True):
    a=iv.exp(12*t);b=iv.exp(-4*t)
    x,y,z=m
    if not odd:x,z=z,x
    return (x*(a-4+3*b)+6*y*(a-b)+z*(a+4+3*b))/8
def elapsed(t):
    m,j=traces()[-2:]
    value=sqrt(iv.exp(R('.54'))/R('.61713520')*4*rr(3*m+6*j))*h/4
    return value
def rms(N,theta):
    q2,q4,q6,q8=map(R,('.042764','.007452','.004655','.00587'))
    gap=max((1-theta).b,abs(1-theta-R('.01569')).b)
    even=sqrt(gap**2*q4/4+gap*q6/24+q8/576)+R('.001375')+theta*q2/4
    odd=sqrt(q6/36+R('.03138')**2*q2/4)
    return even,odd
def resid(N,theta,start):
    x,y=hyper(R('.225'));u,v=hyper(start)
    a,b=rms(N,theta)
    assert x>=u and y-v>=x-u
    return (sqrt((x-u)*a*a+(y-v)*b*b)+N*sqrt(y-v))**2
def window(N,theta=R(0),verbose=True):
    m=polynomial(theta)
    rows,_=prices()
    cap=R('.9')/64
    f=R('.564')
    costs=[]
    for (x,q),(y,v) in zip(rows,rows[1:]):
        costs.append(sqrt(rr(y-x)*fourth(rr(y),m)*rr(q-v)))
    costs[-1]+=costs[-1]*rr(rows[-1][1]/(2*(rows[-2][1]-rows[-1][1])))
    tail=R(0)
    a0,b0=ingredients(N)[-2:]
    q=a0+N
    eps=resid(N,theta,R(0))
    best=(R(1),)
    full=(R(1),)
    W=elapsed(0)
    C,S=hyper(cap)
    by_time=[(C-1)*sqrt(fourth(i*cap,m,False))+S*sqrt(max(R(0),fourth(i*cap,m).b)) for i in range(16)]
    for (x,_),cost in reversed(list(zip(rows,costs))):
        tail+=cost
        t=rr(x)
        # The first j steps have no more than j * .9 / 64 action.
        cutoff=(C-1)*sqrt(fourth(t,m,False))+S*sqrt(fourth(t,m))
        early=W/cap*sum(min(v.b,cutoff.b) for v in by_time)
        vis=sqrt(early+2*f*tail)+sqrt(f*eps)
        sh,ch=hyper(t)
        core=(sh-1)*(1+q*q)+ch*(sqrt(R('.042764'))+b0+N)**2
        total=core+(sqrt(2*tail)+sqrt(resid(N,theta,t)))**2
        best=min(best,(vis.b,x,early.b,tail.b))
        full=min(full,(total.b,x))
    rho,x,w,s=best
    r=sqrt(q*q+full[0])
    if verbose:
        print('theta, main raw cost, split, early, late, W, error, full radius, first-shell radius',
              *map(float,(theta,full[0],x,w,s,W.b,eps.b,r.b,rho)))
    return q.b,r.b,rho
def estimate(even,odd,verbose=True):
    iv.dps=42
    N=M.C.n48(F(even),F(odd),False)
    qs,rs,rhos=zip(*(window(N,R(i)/4,verbose) for i in range(5)))
    q,r,rho=map(min,(qs,rs,rhos))
    return q,r,rho
def price(even,odd,verbose=True):
    iv.dps=42
    assert fee('2.36',verbose=False)<R('.106401e-6')
    q,r,rho=estimate(even,odd,verbose)
    d=c.moments()
    B,V,l,u=c.price4(R('.93'),R('.075'),d,True)
    a=d['lag']
    assert a>2*u and (1+r*r)*(a-2*u)**2<4*(B+V)
    power=a+r*sqrt(4*(B+V)-(a-2*u)**2)+2*q*sqrt(B-l*l)+2*rho*sqrt(V)
    nu=R('.000748')
    noise=2*nu*(2*d['hi']+(q+r)*sqrt(d['hi']/30))+2*nu**2
    total=(power+noise+R('2.36')**2*R('3.26155e-8')).b
    if verbose:print('power, noise, total',power.b,noise.b,total)
    M.rebase.guard()
    return total
if __name__=='__main__':price(*map(F,sys.argv[1:]))
