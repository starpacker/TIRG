"""Independent closed slabs and passive balance tests, no field trajectories."""
from decimal import Decimal as D,getcontext,ROUND_CEILING
getcontext().prec=56
getcontext().rounding=ROUND_CEILING
from kernel import *
from parity_reference import mask
def root(x):return D(x).sqrt().next_plus()
def check(n,d):
    L=D(0)
    for j in range(n+1):
        if j:L+=a*64/n
        a=(D('12.4')+root('12.6')*(root(L)+root(d)))**4/10**7
    return L,L+2*root(L*d)+64*a
for n in (64,128):
    # round entire slabs up; no differences of rounded endpoints
    L,t=check(n,200)
    assert L<7300 and t<125000
    assert check(n,38)[1]<143 and check(n,45)[1]<191 and check(n,60)[1]<350
    bound=2*385*D(-200).exp()*(144+D(143).exp())
    bound+=2*227*(48*D(-38).exp()+207*D(-45).exp()+125000*D(-60).exp())+D('2e-70')
    assert bound<D('1e-12')
    print('independent slab cap',n,float(bound))
def test(h):
    x=mask[None].astype(complex)/np.sqrt(123)
    lo=1;hi=25
    for _ in range(60):
        r=(lo+hi)/2
        if scale(x*r,h)[0]>.5:lo=r
        else:hi=r
    X=x*r;Y=X*.989;peak=0
    for flag in [True,False]:
        a,s,v,t,w=evaluate(X,Y,h,flag)
        for g in [0,.02,-.02]:
            def density(x,y):
                b,f,H=terms(x,h,flag)
                p=scale(x,h) if flag else 1-scale(x,h)
                e=y-x-h*(b+g*f)
                return np.log(p)-H-dot(e,e)/(4*h)+np.minimum(0,evaluate(x,y,h,flag)[0])
            err=abs(density(X,Y)-density(Y,X)-g*(s-t)+g*g*(v-w))
            peak=max(peak,err[0]);assert err<1e-8
    Z=x*0
    for u,branch in [(.25,True),(.75,False)]:
        _,_,_,_,k=step(X,Z,np.log(np.array([u])),h,.02,True)
        assert k[0]==branch
    print('transition check',h,scale(X,h)[0],peak)
for h in [.001,.0005]:test(h)
# independent check of the TV integration identity, including nonzero sign
from scipy.integrate import quad
for p in [np.array([.24,.1,.66]),np.array([.2,.6,.2])]:
 q=p[::-1]
 m=np.log(max(p/q))
 a=quad(lambda t:(1+np.exp(-t))*np.maximum(0,p-np.exp(t)*q).sum(),0,m)[0]
 assert abs(p@np.log(p/q)-a)<1e-13
 print('finite integral',a)
from fractions import Fraction as Q
import itertools
M=sum(Q(9*s,3*(1+9*s)) for s in (sum(j*j for j in v) for v in itertools.product(range(-3,4),repeat=3)) if s<=9)
assert M<Q('39.611') and M<Q('6.3')**2 and 15*M*M<Q('12.4')**4
print('M',float(M))
