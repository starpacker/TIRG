"""Predictable drift cap and high-action debit. No trajectory or integration points."""
from drift import *
from matched import gnorm,xnorm,fact,comb
from itertools import product
from hit import prob
from fractions import Fraction
import math

@lru_cache(None)
def bare():
    return sum(1/R(1+9*t) for i in product(range(-3,4),repeat=3)
                      if (t:=sum(v*v for v in i))<=9)

@lru_cache(None)
def base(N,m,tick,res):
    t=R(tick)/res
    p=N*iv.exp(-t)*(1+t if m==2 else 1)
    return min(R(1),p.b)

@lru_cache(None)
def marginal(i,m,tick,res):
    t=R(tick)/res
    j,k=(i+1)%3,(i+2)%3
    N=n[i] if m==1 else 12
    p=base(N,m,tick,res)
    if not tick:return p
    s=2/R(q[i]) if m==1 else 2/R(q[j])+2/R(q[k])
    beta=s*(bare()-s)/4+s*s/8
    theta=t*t/6/(q[i]**2 if m==1 else q[j]*q[k])
    # Probability under the bare independent exponential powers.
    gamma=iv.exp(-t)
    if m==2:gamma*=sqrt(iv.pi*t/2)*(1+3/(8*t))
    return min(p,(N*iv.exp(beta-theta)*gamma).b)

def option(p,v,stop,age=0):
    # Upper for E W(W-v)_+ 1_E. Both score signs are priced separately.
    assert v>0
    q=p/2
    K,U=arrays(stop,age)
    P=float(q.b)
    V=float(v.mid)
    d=np.maximum(0.,K-V/2)
    a=1+d*math.sqrt(P)/np.maximum(U,1e-90)
    score=(U+d*math.sqrt(P))**2-(V*V/4)*P
    v0=4*K*np.maximum(V-K,0.)/(V*V)
    sel=np.where(2*K<=V,U*U,np.where(a*v0>1,U*U/np.maximum(v0,1e-90),score))
    k,r=clock_calls(stop,age)[int(np.argmin(sel))]
    d=k-v/2
    if d<=0:ans=r*r
    else:
        alpha=1+d*sqrt(q)/r
        fee=max(R(0),(alpha*d*d/(alpha-1)-v*v/4).b)
        ans=alpha*r*r+q*fee
        if k<v:
            alt=v*v/(4*k*(v-k))*r*r
            ans=min(ans.b,alt.b)
    return min(price(p,stop,age),(ans+q*max(R(0),(1-v).b)).b)

@lru_cache(None)
def exposure(i,m,stop,res=4,age=0):
    assert m in (1,2) and 0<stop<=CAP
    d=2*m
    high=64
    # Deterministic dual points. They do not define any confidence event.
    L=([42,32,22] if m==1 else [2,3,6])[i]
    v=R(0)
    for tick in range(high*res):
        t=R(tick)/res
        u=R(tick+1)/res
        p=marginal(i,m,tick,res)
        v+=option(p,L/(u/m)**m,stop,age)*((u**d-t**d)/m**d)
    rate=R(1)/2-(R(d-1)+R(m-1)/2)/high
    assert rate>0
    p=base(n[i] if m==1 else 12,m,high,1)
    extra=iv.exp(6*R(stop)/100)*sqrt(p)*d*high**(d-1)/(m**d*rate)
    return L,sqrt(v+extra)

def revised(stop=110,verbose=False,res=4,age=0):
    d=[];g=[]
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        for m,t,u,v,w in [(2,d,D2,D4,q[j]*q[k]),(1,g,G2,G4,q[i])]:
            L,P=exposure(i,m,stop,res,age)
            phi=sqrt(L*num(u[i])**2+P*num(v[i])**2)
            t.append(4*h*c[i]*phi/sqrt(R(w)))
            if verbose:print('i, multiplicity, L, residual, factor',i,m,L,float(P.b),float((phi/num(v[i])).b))
    return [sum(d[i]*a[i]**r+g[i]*b[i]**r for i in J)/16 for r in (3,2,1,0)]

def normal(p):
    assert p%2==0
    return R(fact(p//2))**(1/R(p))

@lru_cache(None)
def jump(i,p):
    return sqrt(8*h)*normal(p)+h*gnorm(i,p)

def pair(j,k,p):
    return normal(p)**2/sqrt(R(q[j]*q[k]))

@lru_cache(None)
def clean(p):
    # Exact symmetric secant. Forward and backward innovations are
    # independent only at their own endpoint.
    assert p%4==0
    total=sum(c)/2*math.prod(jump(i,3*p) for i in J)
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        free0=sqrt(8*h)*normal(p)*pair(j,k,p)
        free1=sqrt(8*h)*normal(3*p)*pair(j,k,3*p//2)
        grad=h*gnorm(i,3*p)*pair(j,k,3*p//2)
        total+=abs(c[i]-c[j]-c[k])*((free0+free1)/2+grad)
    return total

def debit(stop,p=12):
    assert stop<=CAP
    cap=F(stop,100)
    if stop==CAP:return R(0)
    a0=prob(64,cap)
    a1=price(rr(c18.probability(cap)),CAP)
    return clean(p)**2*a0**(1-R(4)/p)*a1**(R(2)/p)

if __name__=='__main__':
    from observer_charge import moment
    import sys
    s=int(sys.argv[1]) if len(sys.argv)>1 else 110
    res=int(sys.argv[2]) if len(sys.argv)>2 else 4
    print('stop,res',s,res)
    r=revised(s,True,res)
    print('drift L2',*[float(x.b) for x in r])
    M,cost=moment(r)
    for p in (8,12,16,20):
        h0=debit(s,p)
        m=M+h0
        kl=2*((R('.0004406207')-cost)/250)**2/m
        print('p, clean Lp, early debit, M, KL',p,*[float(x.b) for x in (clean(p),h0,m)],float(kl.a))

