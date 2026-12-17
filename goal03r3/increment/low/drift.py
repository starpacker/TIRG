"""Stopped B predictable L2 prices, certified by clock calls and static tails."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from matched import F,R,iv,sqrt,h,c,n,q,a,b,J,rr,num
from layer import step,seed,cdf,grid_up,grid,c18
from functools import lru_cache
import numpy as np
iv.dps=46
D4=('.474314','.455066','.435090')
G4=('.549428','.549526','.550011')
D2=('.313569','.280129','.205248')
G2=('.069011','.084499','.119186')
CAP=224
FULL=1+R('.229')**2+R('.501')**2

def z2(p):
    if p>=1:return 0
    z=max(0,seed(p)-5)
    assert cdf(z)*2>=p
    return z

def tail(z):
    if z<=-18*step:return R(1)
    return cdf(min(z,18*step))

@lru_cache(None)
def clock_row(i):
    x=F(i-1,100)
    t=R(i)/100
    p=min([F(1)]+[u/(x-l) for l,_,u,_,_ in grid if l<x]
                  +[u for l,u in c18.stops if l<=x])
    sig=sqrt(2*t)
    z=z2(rr(p).b)-grid_up(2*sig)
    return iv.exp(2*t)/50,z,3*sig/2,1/sig

@lru_cache(None)
def clock_calls(stop=CAP,age=0):
    if age:
        from prefix_clock import optimized
        return optimized(stop,age)
    assert 0<stop<=CAP
    rows=[]
    for j in range(0,100):
        logk=R(j)*4/25
        total=R(0)
        for i in range(1,stop+1):
            f,z,base,scale=clock_row(i)
            u=-grid_up(base-logk*scale)
            total+=f*tail(max(z,u))
        rows.append((iv.exp(logk),sqrt(total)))
    return rows

@lru_cache(None)
def arrays(stop,age=0):
    k,r=zip(*clock_calls(stop,age))
    return np.array([float(x.b) for x in k]),np.array([float(y.b) for y in r])

def price(p,stop=CAP,age=0):
    p=min(R(1),p.b)
    if p>=1:return FULL
    t=R(stop)/100
    z=z2(p)
    shift=grid_up(2*sqrt(2*t))
    fixed=iv.exp(2*t)*(tail(z-shift)+tail(z+shift-3))
    assert R(shift-3)/step<=2*sqrt(2*t)
    r=sqrt(p/2)
    # A float chooses one of the valid bounds. All payments use intervals.
    K,U=arrays(stop,age)
    k,f=clock_calls(stop,age)[int(np.argmin(K*float(r.b)+U))]
    alt=p/2+(k*r+f)**2
    static=p+R('.458')*sqrt(p*(1-p))+FULL-1
    return min(FULL.b,static.b,fixed.b,alt.b)

@lru_cache(None)
def factor(N,m,stop=CAP,res=4):
    assert m in (1,2)
    d=2*m
    high=80
    v=R(0)
    for i in range(high*res):
        t=R(i)/res
        p=N*iv.exp(-t)*(1+t if m==2 else 1)
        v+=price(p,stop)*(((t+1/R(res))**d-t**d)/m**d)
    # Trivial deterministic-clock L^4 and Cauchy on the unbounded slice.
    rate=R(1)/2-(R(d-1)+R(m-1)/2)/high
    assert rate>0
    p=N*iv.exp(-high)*(1+high)**(m-1)
    extra=iv.exp(6*R(stop)/100)*sqrt(p)*d*high**(d-1)/(m**d*rate)
    return (v+extra)**R('.25')

def factors(stop=CAP):
    return [factor(i,1,stop) for i in n],factor(12,2,stop)

def drifts(stop=CAP):
    T,P=factors(stop)
    d=[];g=[]
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        d.append(4*h*c[i]*P/sqrt(R(q[j]*q[k])))
        g.append(4*h*c[i]*T[i]/sqrt(R(q[i])))
    return d,g

def prices(d4=D4,g4=G4,stop=CAP):
    d,g=drifts(stop)
    return [sum(d[i]*num(d4[i])*a[i]**r+g[i]*num(g4[i])*b[i]**r for i in J)/16 for r in (3,2,1,0)]

if __name__=='__main__':
    from flow import rates
    from observer_charge import price as endpoint
    print('k, E(W-k)_+^2')
    for k,s in clock_calls()[::10]:print(float(k.mid),float((s*s).b))
    T,P=factors()
    print('G and D multipliers',*[float(x.b) for x in [*T,P]])
    d,g=drifts()
    print('coefficient d, g',*[float(x.b) for x in [*d,*g]])
    r=prices()
    for i,p in enumerate(r):
        print('lag, drift L2, ratio',i,p.b,float((p/rates(D4,G4)[i][0]).b))
    endpoint(drift=r)

