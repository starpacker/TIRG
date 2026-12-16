"""Interval prices for single-stage active-action caps. No simulated samples."""
from tailprice import *
from collections import Counter
from itertools import product
def checks():
    waves={s:9*sum(i*i for i in s) for s in product(range(-3,4),repeat=3) if sum(i*i for i in s)<=9}
    assert len(waves)==123
    tri=Counter()
    for i,ki in waves.items():
        for j,kj in waves.items():
            k=tuple(-u-v for u,v in zip(i,j))
            if k in waves:tri[ki,kj,waves[k],k]+=1
    q0=R('2.67010586735269')
    h=R('.001')
    q={i:i+q0 for i in set(waves.values())}
    a={i:iv.sqrt(1-2*h*q[i]) for i in q}
    L=sum(R('.02')*k/q[k] for k in waves.values())*h*q0/(1-a[0])*(1-(1-R('.94')*(1-a[0]))**64)
    f={}
    for i,j,k,_ in tri:
        if (i,j,k) in f:continue
        t=1-a[i]*a[j]*a[k]
        scale=h/300*(1-(1-R('.94')*t)**64)/t
        c=scale*sum(q[w]*(u+v-w)*a[u]*a[v] for u,v,w in ((i,j,k),(j,k,i),(i,k,j)))
        assert c>=0
        f[i,j,k]=c
    def bound(qb):
        V={k:R(0) for k in waves}
        b=[]
        shift=0
        for (i,j,k,z),n in tri.items():
            c=f[i,j,k]
            V[z]+=36*n*c*c/(i+qb)/(j+qb)/(k+qb)
            if k==0:
                assert i==j
                b.extend([3*c/(i+qb)/iv.sqrt(qb)]*n)
                shift+=3*n*c*(1/(i+qb)-1/q[i])
        v=sum(V.values());r=max(w.b for w in V.values())
        return (L+shift)/iv.sqrt(qb),v,r,sum(b),max(t.b for t in b)
    l,v,r,b,m=bound(q0)
    a0,v0,*_=bound(R(1))
    print('gamma parameters',*(float(x.b) for x in (l,v,r,b,m)),flush=True)
    print('bare linear, third, z',*(float(x.b) for x in (a0,iv.sqrt(v0/6),l*l+v/6)),flush=True)
    assert l<R('.208') and v<R('.0251') and r<R('.000331')
    assert b<R('.0365') and m<R('.000754')
    assert l*l+v/6<R('.048')
    assert a0<R('.343') and v0/6<R('.071')**2
    jensen=sum(1/(1+R(k)) for k in waves.values())**2/8
    assert jensen<R('2.172')
    assert iv.exp(3*(q0-1)**2/2+jensen-sum(iv.log(q[k]/(k+1)) for k in waves.values())/2)<28
def boundu(p):
    # scalar chaos integration by parts and matrix Gaussian trace recursion
    assert p%2==0
    l,v,r,b,m=map(R,('.208','.0251','.000331','.0365','.000754'))
    if p==2:return iv.sqrt(l*l+v/6)
    hs=v+(p-2)*r
    op=(prod(range(1,p,2))*v*r**(p//2-1))**(R(2)/p)
    g=(hs+(p-2)*op)/2
    z=2*((p+3)//4)
    return iv.sqrt((p-1)*(l*l+4*l*g0moment(z)**(R(1)/z)/3+g/3))
@lru_cache(None)
def g0moment(n):
    if n==0:return R(1)
    return sum(comb(n-1,r-1)*g0moment(n-r)*prod(range(1,r))*R('.0365')*R('.001508')**(r-1) for r in range(2,n+1))
@lru_cache(None)
def u(p):
    if p==0:return R(1)
    if p==2:return boundu(2)
    l,v,r,b,m=map(R,('.208','.0251','.000331','.0365','.000754'))
    hs=v+(p-2)*r
    op=(prod(range(1,p,2))*v*r**(p//2-1))**(R(2)/p)
    g=(hs+(p-2)*op)/2
    z=2*((p+3)//4)
    aa=(4*l*g0moment(z)**(R(1)/z)+g)/3
    x=boundu(p)
    for _ in range(28):x=((p-1)*(l*l*u(p-2)**(p-2)+x**(p-2)*aa))**(R(1)/p)
    return x
@lru_cache(None)
def boundw(p):
    # coefficients of (1+s+s^2/2)^p
    co=[R(1)]
    for _ in range(p):
        nxt=[R(0)]*(len(co)+2)
        for i,w in enumerate(co):
            nxt[i]+=w
            nxt[i+1]+=w
            nxt[i+2]+=w/2
        co=nxt
    return (28*sum(co[i]*u(i)**i if i else R(1) for i in range(0,2*p+1,2)))**(R(1)/p)
def cap(D='0.8'):
    k=F(D)
    c=rr(k)/64
    powers=range(8,44,2)
    moment={p:boundw(p)**2 for p in powers}
    def delta(t):
        u=rr(t)/64
        return iv.exp(2*u)+iv.exp(2*c)-2*iv.exp(2*iv.sqrt(u*c))
    s=R(0)
    t=k
    levels=[(F('1.6'),F('.005')),(F('3'),F('.02')),(F('6'),F('.1')),(F(14),F('.5'))]
    for top,step0 in levels:
        while t<top:
            y=min(top,t+step0)
            pi=prob(t)
            z=min((val*pi**(1-R(2)/p)).b for p,val in moment.items())
            s+=z*(delta(y)-delta(t))
            t=y
    far=2*prob(t)**(R(4)/5)*iv.exp(R('2.172')/5)*norm_w(10)**2
    print('D cap, main squared, far squared, L2',D,*(float(x.b) for x in (s,far,iv.sqrt(s+far))),flush=True)
    return iv.sqrt(s+far)
if __name__=='__main__':
    checks()
    for p in [4,8,12,16,20,24,28]:print('p,u,w',p,float(u(p).b),float(boundw(p).b))
    assert cap('.8')<R('5.348e-6')
    for k in ['.9','1.0']:cap(k)
