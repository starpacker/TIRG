"""Charge the weight of a large early field, without independence or a static sample."""
from matched import *
from calendar_bound import grid,grid_up,cdf,c18,rr,seed,step
from scipy.special import ndtr,ndtri
from math import exp
iv.dps=46
CAP=F('2.24')
def tailcut(p):
    # Q(z) >= p.
    if p>=1:return -18*step
    z=seed((2*p).b)-5
    if z<=-18*step:return -18*step
    z=min(z,18*step)
    assert cdf(z)>=p
    return z
@lru_cache(None)
def schedule():
    # Each stopping argument is valid at every prefix, including step 64.
    # Use only the unconditional law for L_64. x and t are in action units.
    cost=R(0)
    prices=[]
    for ix in range(224,16,-1):
        y=F(ix,100);x=y-F(1,100)
        if ix%5==0 or ix==224:prices.append((rr(y),sqrt(cost)))
        p=min([F(1)]+[u/(x-t) for t,_,u,_,_ in grid if t<x])
        if p>=1:
            phi=R(1)
        else:
            z=tailcut(rr(p))
            k=grid_up(sqrt(8*rr(y)))
            phi=cdf(max(-18*step,z-k)) if z-k>-18*step else R(1)
        cost+=R(2)/100*iv.exp(2*rr(y))*phi
    return prices
@lru_cache(None)
def candidate():
    return [(float(t.mid),float(r.b)) for t,r in schedule()]
def static(p):
    # Optional quadratic growth bound from the known stopped parity radii.
    return min((1+R('.229')**2+R('.501')**2).b,
        (p+R('.458')*sqrt(p)+R('.229')**2+R('.501')**2).b,
        (R('2.367305')**2*p**(R(1)/6)).b)
def upper(p):
    if p>=1:return static(R(1))
    z=tailcut(p)
    values=[(exp(s)*ndtr(z*(-1/step)+(8*s)**.5)**.5+r)**2 for s,r in candidate()]
    j=values.index(min(values))
    t,r=schedule()[j]
    k=grid_up(sqrt(8*t))
    phi=cdf(z-k) if z-k>-18*step else R(1)
    return min(static(p),(iv.exp(t)*sqrt(phi)+r).b)
def power(N,b=1,res=4):
    # x is exponential for one leg, Gamma(2) for a complementary pair.
    assert b in (1,2) and N in (3,6,12)
    d=2*b
    stop=90
    s=R(0)
    for i in range(res*stop):
        t=R(i)/res
        p=N*iv.exp(-t)*(1+t if b==2 else 1)
        s+=upper(p.b)*(((t+1/R(res))**d-t**d)/b**d)
    # For t>=stop, polynomial growth <= exp[k*(t-stop)/stop].
    rate=R(1)/6-(R(d-1)+R(b-1)/6)/stop
    assert rate>0
    extra=d*R(stop)**(d-1)*R('2.367305')**2*(N*iv.exp(-stop)*(1+stop)**(b-1))**(R(1)/6)/(b**d*rate)
    return (s+extra)**R('.25')
def factors(verbose=False):
    T=[power(i) for i in n]
    P=power(12,2)
    if verbose:
        for u,v in schedule():
            if int(float(u.mid)*100+.1) in (20,25,30,40,50,60,80,100,150):
                print('clock, L2 after stop',float(u.mid),float(v.b))
        print('multipliers for G, D',*[float(x.b) for x in (*T,P)])
    return T,P
def drifts(T,P):
    d=[];g=[]
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        d.append(4*h*c[i]*P/sqrt(R(q[j]*q[k])))
        g.append(4*h*c[i]*T[i]/sqrt(R(q[i])))
    return d,g
if __name__=='__main__':
    T,P=factors(True)
    _,_,d0,g0=fixed()
    d,g=drifts(T,P)
    print('prices and ratios')
    for t,u in zip(d+g,d0+g0):print(t.b,float((t/u).b))
