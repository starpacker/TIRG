"""Retained true-K increments controlled by the common K/H prefixes of camera B."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from goal03r3.increment.low.price import rounded,estimate
import polar as P
from charge import value as single_power
from centered import n48
from power_window import prices,band,hyper,rr
from mpmath import iv
R=iv.mpf
sqrt=iv.sqrt
h=P.h
iv.dps=47
@lru_cache(None)
def knots(n):
    assert 1<=n<=16
    rows,_=prices()
    rows=[(x*F(n,16),y*F(n,16)) for x,y in rows]
    cost=[]
    m2,m4=R('.042764'),R('.007452')
    for (x,y),(u,v) in zip(rows,rows[1:]):
        b=rr(u)
        z=iv.exp(12*b)
        r=iv.exp(-4*b)
        M=((z-4+3*r)+6*m2*(z-r)+m4*(z+4+3*r))/8
        cost.append(sqrt(rr(u-x)*M*rr(y-v)))
    cost[-1]+=cost[-1]*rr(rows[-1][1]/(2*(rows[-2][1]-rows[-1][1])))
    return rows,cost
def radius(N,n):
    m2,m4,m6=map(R,('.042764','.007452','.004655'))
    q=(sqrt(m4/4+m6/24+R('.00587')/576)+R('.001375')+N).b
    if n==0:return q
    err=(sqrt(m6/36+R('.03138')**2*m2/4)+N).b
    odd=(sqrt(m2)+err).b
    rows,costs=knots(n)
    endpoint=rr(rows[-1][0])
    assert rows[-1][0]==F('.9')*n/64
    aggregate=R(0)
    best=R(100)
    for ((x,_),z) in reversed(list(zip(rows,costs))):
        t=rr(x)
        aggregate+=z
        c,s=hyper(t)
        growth=(c-1)*(1+q*q)+s*odd**2
        error=band(t,endpoint,q,err)
        fee=growth+2*(sqrt(aggregate)+sqrt(error))**2
        best=min(best,fee.b)
    return sqrt(q*q+best).b

def tilt(mean,rms,r):
    if rms**2>(1+r*r)*mean**2:
        return mean+r*sqrt(rms*rms-mean*mean)
    return min((mean+r*rms).b,(rms*sqrt(1+r*r)).b)

@lru_cache(None)
def jump(j,k,l):
    v,w=P.jump(j,k,l)
    if not l:return v,w
    # E |X_j|^2 |eta'_k|^2, eta' is the unit reverse innovation.
    rev=sqrt(single_power(j)+sqrt(2*l*P.dirf(j)))
    newer=sqrt(h*l/2)*(sqrt(single_power(j))+rev)+h*P.xnorm(j,4)*P.gnorm(k,4)
    return min(v.b,(newer**2).b),w

def lowmode(i,l,r):
    k0=max(0,3-l)
    j,k=(i+1)%3,(i+2)%3
    a=P.c[i]*P.a[i]**k0
    b=P.c[j]*P.b[j]**k0
    c=P.c[k]*P.b[k]**k0
    step=h if l!=4 else R(0)
    B=b*(1-step*P.q[k])
    C=c*(1-step*P.q[j])
    T=B+C-a
    v,w=jump(j,k,l)
    s,t=jump(k,j,l)
    upper=T*T*P.pair2(j,k)+abs(T)*(B+C)*P.offdiag(j,k,l)+a*(B*v+C*s)
    y=P.pair4(j,k)
    z=P.product_price(j,k,l)
    first=a*max(R(0),(-T).b)*y+(B+C)*max(R(0),T.b)*z+a*(B*w+C*t)
    second=(abs(T)*sqrt(y)+B*sqrt(w)+C*sqrt(t))**2
    new=sqrt(tilt(upper,min(first.b,second.b),r))
    if l!=4:
        def drift(j,k):
            terms=[]
            for typ in 'CF':
                x=P.xnorm(j,4)*P.value(typ,k,4)
                y=P.xnorm(j,8)*P.value(typ,k,8)
                terms.append(sqrt(tilt(x*x,y*y,r)))
            return sum(terms)
        new+=h*(b*drift(j,k)+c*drift(k,j))
    # Both bounds are valid on surviving K prefixes. No averaging of amplitudes.
    return min(P.linear(i,l).b,new.b)
def prices16(radii,verbose):
    out=[]
    for age in range(16):
        l=age%4
        lin=h*sum(lowmode(i,l,radii[age])**2 for i in P.J)
        move=h*h/2*P.work(l)**2
        def moment(i):
            y=sqrt(1+1/R(P.n[i]))/P.q[i]
            return tilt(single_power(i),y,radii[age-l])
        quad=2*h*h*sum((P.c[i]*P.b[i]**(3-l))**2*moment(i) for i in P.J)
        out.append(((lin+move+quad)/16).b)
        if verbose:print('age, weight, linear, displacement, quadratic',age+48,*[float(x.b) for x in (radii[age],lin,move,quad)])
    return out
def noise(r):
    total=R(0)
    for i in P.J:
        j,k=(i+1)%3,(i+2)%3
        a,b,c=P.c[i],P.c[j],P.c[k]
        d=abs(b-a)*sqrt(tilt(*jump(k,j,4),r))+abs(c-a)*sqrt(tilt(*jump(j,k,4),r))
        def inc(i,k):
            return sqrt(8*h)*P.value('z',i,k)+h*P.gnorm(i,k)
        d+=a*sqrt(tilt((inc(j,4)*inc(k,4))**2,(inc(j,8)*inc(k,8))**2,r))
        outer=lowmode(i,4,r)
        x=P.nu[i]*(2*outer**2+12*min(outer,d.b)**2)/32
        total+=min(P.revised_frame(i).b,x.b)
    _,two,three=P.noise()
    return total+two+three
def price(even,odd,stop='.0004406207',verbose=True,cold=False):
    N=n48(even,odd,verbose=False)
    radii=[radius(N,k) for k in range(17)]
    dr,loss,extra=rounded(cold)
    mv=prices16(radii,verbose)
    z=R(0)
    for d,v in zip(dr,mv):z=sqrt((z+d)**2+v)
    nx=noise(radii[16])
    failure=R('.48')**2*R('.0000000326155')
    second=(z*z+nx+extra+failure).b
    mu=(P.num(stop)-loss).a
    assert mu>0
    kl=(2*(mu/250)**2/second).a
    if verbose:
        print('clean, noise, old fees, coupling',*map(lambda x:float(x.b),(z*z,nx,extra,failure)))
        print('mean / .004, second, KL',mu,second,kl)
    return mu,second,kl
if __name__=='__main__':
    print('conditional illustrative inputs .00015 even, .00026 odd')
    price('.00015','.00026')
