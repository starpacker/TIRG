"""Gibbs stop-loss curve for one-step caps and clipped camera transfer."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'duality'))
from capacity import R,iv,rr,sqrt,z,tail,cdf,grid_up,step,seed
from clock import excess
iv.dps=42

def grid(D):
    rows=[(x,s) for x,s in excess if x>=D]
    if rows[0][0]>D:
        x,s=max((x,s) for x,s in excess if x<D)
        y,q=rows[0]
        rows.insert(0,(D,s+(q-s)*(D-x)/(y-x)))
    assert all(x<y and s>q>0 for (x,s),(y,q) in zip(rows,rows[1:]))
    out=[]
    for (x,s),(y,q) in zip(rows,rows[1:]):
        r=seed((s-q)/(y-x))
        assert 0<r<12*step
        out.append((rr(s-q),rr(y-x),1/(16*sqrt(iv.pi*rr(x))),r))
    assert rows[-1][0]==F('3.008')
    return out,rr(rows[-1][1])

def call(v,t,r):
    x=R(r)/step
    w=iv.exp(v*x-t)
    m=(w+iv.exp(-v*x-t))/2
    l=grid_up(v)
    assert R(l-3)/step<=v
    # Price of the stop-loss call under the exact completed even likelihood.
    a=cdf(r-l)+cdf(r+l-3)-2*m*cdf(r)
    assert a.b>=0
    return m,a.b

def tvdetail(rows,last,D,n):
    t=rr(D*n/64)
    v=sqrt(2*t)
    price=m=R(0)
    for dx,dt,coef,r in rows:
        w,y=call(v,t,r)
        m=max(m,(coef*w).b)
        price+=m*dx+coef*y*dt
    return (price+m*last+tail(z(F('3.008')),D*n/64)).b

@lru_cache(None)
def totalvariation(D=F('.9'),block=1):
    assert 16%block==0
    rows,last=grid(D)
    p=[]
    for i in range(block-1,64,block):
        # Rearranged likelihood increases in convex order with deterministic time.
        p.extend([tvdetail(rows,last,D,i)]*block)
    return sum(p[:48]),sum(p)

def clip(m,t):
    # Upper tail only on the endpoint losing mean.
    s=R('.100748')
    p=iv.exp(-m/s)
    r=seed(p.b)-4
    assert r>0 and 2*cdf(r)>=p
    q=R(r)/step
    v=sqrt(2*rr(t))
    assert q>v
    # For z>=q, Q(z-v)+Q(z+v) <= Q(q-v)+Q(q+v) times exp(-(q-v)(z-q)).
    # If x=m+s*u then z>=q+(sqrt((q+1/q)^2+2u)-(q+1/q)).
    return s*tail(r,t)*((q+1/q)/(q-v)+1/(q-v)**2)

def price(m='2.36',D=F('.9'),block=1,verbose=False):
    m=R(m)
    a,b=totalvariation(D,block)
    loss=clip(m,D*3/4)
    total=m*(a+b)+loss
    if verbose:
        print('D block m d48 d64 clip total',D,block,*[float(x.b) for x in (m,a,b,loss,total)])
    return total.b

if __name__=='__main__':
    block=int(sys.argv[1]) if len(sys.argv)>1 else 1
    print('cells',len(grid(F('.9'))[0]))
    best=min((price(R(j)/100,block=block),j) for j in range(220,401))
    price(R(best[1])/100,block=block,verbose=True)
    price('4.2',block=block,verbose=True)
