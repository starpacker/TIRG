"""Deterministic Gibbs Lp prices for the original T4 IBP trial. See far.md."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'adjoint'))
import cap
from cap import R,F,iv,prob,prod,comb,lru_cache,rr
from math import factorial
import bisect
from collections import Counter
from itertools import product as cartesian
L=96
pairs=list(range(4,50,2))+[52,56,60,64,72,80,96,120,144,192]
def high(t):return t.b if hasattr(t,'b') else R(t)
globalforce=False
def normdist(p):return R(prod(range(1,p,2)))**(R(1)/p)
def x4(p):return iv.exp(R('2.172')/p)*(6*p/iv.e)**R('.25')
def G(p):return iv.sqrt(R(6495)+(p-2)*82+(R(123)/2+(p-2)*R('5.55'))*x4(p)**2)
def diff(p):return iv.sqrt(R('.002')*(121+p))+G(p)/1000
def delta8(p):
    p=max(p,8)
    return iv.sqrt(R('.246'))*normdist(p)+R('6.08')*G(p)/1000
def N(p):return R('3.34')/6*x4(3*p)**3
def H(p):return 82+R('5.55')*x4(2*p)**2
def K(p):return iv.exp(R('2.172')/p)*(R('3.63')*iv.sqrt(12*p/iv.e))
def points():
    return [F(27,100)+F(i,100) for i in range(74)]+[F(10+i,10) for i in range(1,131)]
@lru_cache(None)
def cuts():return [(t,prob(t)) for t in points()]
@lru_cache(None)
def force(p):
    if globalforce:return K(p)
    t=R('0.27')
    m=t**(p//2)
    for a,d in cuts():
        z=rr(a)
        if z>t:m+=(z**(p//2)-t**(p//2))*u
        t,u=z,d
    return min(high(K(p)),high((m/R('.016')**(p//2))**(R(1)/p)))
def gradmax(p):
    p=max(p,18)
    return (R(28*14**3)*prod(range(3,p+2,2)))**(R(1)/p)*iv.sqrt(R(41))
def J(p):
    # J=2 partial_y log alpha; ||(x+2y)d^2/6||_2
    return x4(2*p)*delta8(4*p)**2/2+H(2*p)*G(2*p)/1000
def mgf(p,v,r):
    return (R(prod(range(1,p,2)))*v*r**(p//2-1))**(R(2)/p)
def grad0(p):
    p=max(p,6)
    v,r,r2=R('1.16'),R('.0144'),R('.0144')
    g=((v+(p-2)*r+(p-2)*mgf(p,2*v,r2))/2)**R('.5')
    return (R('.341')+g)*R(28)**(R(1)/p)
def avg(p):
    return grad0(p)+R('3.01')*diff(2*p)**2/6
def u(p):return R(28)**(R(1)/p)*cap.u(p)
def du(p):
    # delta cubic is coefficientwise bounded by its n=1 terms.
    l=R('.00351')
    v,r=R('.000450'),R('.000009')
    g=(v+(p-2)*r+(p-2)*mgf(p,v,r))/2
    return (l*normdist(p)+iv.sqrt((p-1)*g/3))*R(28)**(R(1)/p)
def trial(p):
    if p<=42:return cap.boundw(p)
    return 1+u(p)+u(2*p)**2/2
@lru_cache(None)
def polyk(k,p):
    if not k:return R(1)
    return (iv.sqrt(R('.0005'))*force(p*k))**k*(p-1)**(R(k)/2)/iv.sqrt(R(factorial(k)))
@lru_cache(None)
def exponent(p,kind):
    if kind in {'u','w','1u'} and p>42:return R('+inf')
    if kind.startswith('P'):return polyk(int(kind[1]),p)
    if kind=='1u':return 1+u(p)
    if kind=='GJ':return G(p)+J(p)
    if kind=='B0':return G(p)+J(p)/2
    if kind=='DF':return R('.36')*gradmax(p)
    if kind=='xi':return iv.sqrt(R('.002'))*normdist(p)
    if kind=='zero':return R('5.26')*normdist(p)
    return dict(G=G,J=J,u=u,w=trial,du=du,H=H,F=force,g=grad0,a=avg)[kind](p)
@lru_cache(None)
def product(p,labels):
    if not labels:return R(1)
    if len(labels)==1:
        i=bisect.bisect_left(pairs,p)
        return high(exponent(pairs[i],labels[0])) if i<len(pairs) else R('+inf')
    z=R('+inf')
    for a in pairs:
        if a<=p:continue
        b=p*a/(a-p)
        if b>pairs[-1]:continue
        row=high(exponent(a,labels[0])*product(b,labels[1:]))
        if row<z:z=row
    return z
def price(p):
    def f(*args):return product(F(p),tuple(args))
    db=f('du','1u')+R('.024')
    passive=f('GJ','a','1u')+f('zero','1u')+f('a','g')
    active=R(0)
    for j in range(4):
        z='P%d'%j
        main=f(z,'B0','F','w')+f(z,'J','F','w')/2+f(z,'1u','g','F')
        if j>=1:main+=(f('P%d'%(j-1),'H','F','F','w')/1000+f('P%d'%(j-1),'DF','F','xi','w'))/2
        if j>=2:main+=f('P%d'%(j-2),'DF','F','F','w')/2000
        active+=main/(j+1)
    total=db+(passive+active)/1000
    print('p, terms, total',p,*(float(high(v)) for v in (db,passive,active,total)))
    return total
def far():
    global globalforce
    globalforce=True
    for f in (product,exponent,polyk,force):f.cache_clear()
    s=price(4)
    print('large F price',float(high(s*s*iv.sqrt(2*prob(F(14))))))
def proof():
    wave={p:9*sum(i*i for i in p) for p in cartesian(range(-3,4),repeat=3) if sum(i*i for i in p)<=9}
    assert len(wave)==123 and sum(wave.values())+123==6495
    q0=R('2.67010586735269')
    q={i:q0+i for i in set(wave.values())}
    a={i:iv.sqrt(1-q[i]/500) for i in q}
    linear=R('.00094')*iv.sqrt(q0)*sum(R('.02')*i/q[i] for i in wave.values())
    assert linear<R('.00351')
    masses=[Counter() for _ in range(5)]
    lap=R(0)
    weights={}
    for x,i in wave.items():
        for y,j in wave.items():
            z=tuple(-u-v for u,v in zip(x,y))
            if z not in wave:continue
            k=wave[z]
            if (i,j,k) not in weights:
                raw=sum(q[w]*(u+v-w)*a[u]*a[v] for u,v,w in ((i,j,k),(j,k,i),(i,k,j)))/300000
                scale=1-a[i]*a[j]*a[k]
                assert raw>=0
                weights[i,j,k]=raw/scale,raw*R('.94')
            c,d=weights[i,j,k]
            if k==0:lap+=6*c
            masses[0][x]+=36*c*c/(q[i]*q[j])
            masses[1][z]+=36*c*c/(q[i]*q[j])
            masses[2][z]+=9*c*c
            masses[3][z]+=36*d*d/(q[i]*q[j]*q[k])
    assert lap<R('5.26') and sum(masses[0].values())<R('1.16')
    assert max(v.b for slot in masses[:2] for v in slot.values())<R('.0144')
    assert max(v.b for v in masses[2].values())<R('3.01')**2
    assert max(v.b for v in masses[3].values())<R('.000009')
    assert sum(masses[3].values())<R('.00045')
    print('linear variation, laplacian, gradient trace, delta trace',*(float(high(x)) for x in (linear,lap,sum(masses[0].values()),sum(masses[3].values()))))
if __name__=='__main__':
    proof()
    for p in [8,12,16,20,24]:
        print('norms',p,*(float(high(f(p))) for f in (G,J,force,gradmax,grad0,u,du,trial)))
    for p in [8,10,12]:price(p)
    far()
