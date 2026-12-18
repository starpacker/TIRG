"""Costs of positive equivariant Gaussian wing factors and certified tail events.
No trajectories. Reuses only original var and the corrected 03R.3 path bounds.
Arithmetic in mp intervals except display and an integer proposal with post-checks.
"""
from mpmath import iv
from pathlib import Path
import numpy as np
from math import ceil, prod
iv.dps=70
R=iv.mpf
log,exp,sqrt=iv.log,iv.exp,iv.sqrt
base=Path(__file__).resolve().parents[2]
q=(10,19,46)
V=tuple(R(str(z))/10**6 for z in [747,438,223])
H=122
def check():
    assert __debug__
    v=np.load(base/'out/steady/anchor.npz',allow_pickle=False)['var']
    assert v.shape==(3,)
    for a,b in zip(v,V):
        n,d=float(a).as_integer_ratio()
        assert b<R(n)/d<b+R('1e-6')
    # Genuine tool-generated negative log bounds, conditional on their original inputs.
    for t,r in [(330,'165.755'),(14,'51.794')]:
        assert f'active t, log cost lower {t} {r}' in (base/'goal03r3/stacked_clock/intervals.txt').read_text(encoding='utf8')
    print('var, gain removed',v)
def alias(L,n=24):
    b=2*exp(-R(L))/(1-exp(-3*R(L)))
    assert b<1
    eta=1-((1-b)/(1+b))**n
    return eta
def displacement(B):
    h=R('.001')
    return [[(2*sqrt(k*h*B)+h*(24*R(B))**R('.75')/6)/(1-h*t/2) for t in q] for k in (4,8)]
def radius(D,L,w):
    ns=[]
    for row in D:
        for v,r in zip(V,row):
            a=(r/sqrt(v)+2*sqrt(w))*2*sqrt(L)/iv.pi
            i=ceil(float(a.b))
            assert i-1<a<i
            ns.append(i)
    return ns,prod((2*i+1)**2 for i in ns)
def transfer(L,delta):
    eta=alias(L)
    high=(H+1)*(eta+delta)
    low=2*eta/(1-eta)+(exp(R(H))-1+H)*delta
    quad=4*(eta**2+2*eta*delta+delta)
    return eta,high,low,quad
def local(eta,delta):
    # For v=J, t_N in [(1-eta) v-eta sqrt(2v)-d, v+a²+a sqrt(2v+a²)+b].
    a=eta/(1-eta)
    d=(1+H)*delta
    b=(exp(R(H))-1+H)*delta
    # Width of inverse image, normalized by its smallest I after baseline intersection.
    tot=0
    for weight,L in ((1,'1.617033e-8'),(2,'2.1169334223e-5')):
        A=R('1.8e-16')
        B=R('1.1e-19')
        S=R(L)+B
        # exact t_N at minimal I, then exact v_max, express v_max/S
        y=1+(b+d+a*a)/S+a*sqrt((2+a*a/S)/S)
        u=eta/sqrt(2*S)
        up=((u+sqrt(u*u+(1-eta)*y))/(1-eta))**2
        tot+=weight*log(up*(1+B/R(L))+A/R(L))
    return tot
def price(L,B,w,t=330):
    cr={330:R('165.755'),14:R('51.794')}[t]
    b=B-log(48+5/R('.113'))
    assert b>t
    # A single event on four ordinary wing increments; clock stopped at t.
    fee=exp(-cr)+exp(-(sqrt(b)-sqrt(t))**2)+R('1.1e-72')
    delta=fee+27*exp(-R(w))
    eta,hi,lo,quad=transfer(L,delta)
    ns,rank=radius(displacement(B),L,w)
    print('L,B,w,t',L,B,w,t,'indices',ns)
    print('one wing terms, two wings dense, log10',rank,rank**2,float((2*log(R(rank))/log(R(10))).b))
    print('clean, omitted, alias, J-Jn upper, Jn-J upper, E squared',*[float(z.b) for z in (fee,delta,eta,hi,lo,quad)])
    print('W cap, exact retained and baseline floor, uniform',
          float((iv.log(1+(hi+lo)/R('1.617033e-8'))+2*iv.log(1+(hi+lo)/R('2.1169334223e-5'))).b))
    print('W cap, exact retained and baseline floor, directional (incl. 210 transfer)',float(local(eta,delta).b))
    return delta,eta,hi,lo,quad,rank
if __name__=='__main__':
    check()
    delta,eta,hi,lo,quad,rank=price(46,1000,178)
    assert delta<R('2.2e-72') and eta<R('1.1e-18')
    assert hi<R('1.4e-16') and lo<R('2.4e-18') and quad<R('4.84e-36')
    price(34,970,155)
    price(28,950,150)
    dx,ex,_,_,_,n=price(16,950,150)
    assert local(ex,dx)<R('.248') and n>48*10**36
    price(14,950,150)
    # This last version can only afford a one-sided J upper.
    price(28,130,33,14)
