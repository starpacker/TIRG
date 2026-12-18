"""Accepted-count damping with radial covariance retained. No trajectory draws."""
from energy import *
from weights import S,n
from cubic import moments as sourceT
from q4 import moment as q4moment
from formula import operate
from collections import Counter
import curved,power
Ar=[x*x for x in A]
A0=rad(1)
def mul(x,y):return tuple(a*b for a,b in zip(x,y))
def root4(z):return sq(sq(z))
@lru_cache(None)
def basis_q4(k):return q4moment(k)[-1]
def gamma4(weights):
    total=Counter()
    for x,y in zip(S,weights):
        total[tuple(sorted(map(abs,x)))]+=y
    m=sum(rr(v)*root4(rr(basis_q4(k))) for k,v in total.items())
    return m*h/2*root4(R('2.74'))
@lru_cache(None)
def prices(w):
    mu,v=operate(w)
    return rr(mu),sq(rr(v)*R('2.74')),gamma4(w)
def samples(z):
    q=R('1.000148');p=R('.01719')
    v=q*rr(z[2][1])+p*rr(z[2][0])
    sd=sq(q*q*rr(z[4][2])+2*q*p*rr(z[4][1])+p*p*rr(z[4][0]))
    def cap(n):
        return rr(z[n][-1])+gamma*sum(rr(x)*rr(y) for x,y in zip(z[n],t.transition(n)[-1]))
    return v,sd,cap(4),cap(8)
def product_energy(w,rows):
    m,v,M4=prices(tuple(w))
    second=sum(m*e+v*f for e,f,_,_ in rows)
    fourth=sum(M4*root4(x) for _,_,_,x in rows)
    # fourth = sum_j || gamma_w kappa_j^2 ||_2
    return sigma*sq(second),sigma*sq(fourth)
def cubic(a):
    # Third Wick chaos of C=Pi X^3/6, sum on truncated sphere.
    x=S+[(0,0,0)]
    kv=Q+[1]
    L=math.lcm(*(5*t+3 for t in kv))
    p={k:5*L//(5*q+3) for k,q in zip(x,kv)}
    T=sum(p.values())
    def sub(k,j):return tuple(a-b for a,b in zip(k,j))
    def add(k,j):return tuple(a+b for a,b in zip(k,j))
    two=Counter()
    for k in x:
        for j in x:two[add(k,j)]+=p[k]*p[j]
    out=R(0)
    for k in x:
        raw=[p[j]*two[sub(k,j)] for j in x]
        beta=rr(F(108*sum(raw)**2+3240*sum(a*a for a in raw),(36*L**3)**2))
        lin=abs(rr(F(T,2*L)-a))*sq(rr(F(p[k],L)))*root4(R(3))
        out+=(root4(beta)+lin)**2
    print('Wick drift mismatch L4',ps(sq(out)*root4(R('2.74'))))
    return sq(out)*root4(R('2.74'))


@lru_cache(None)
def history():
    assert iv.exp(R('.54'))/R('.62632568')<R('2.74')
    assert (iv.exp(gamma)+iv.exp(-gamma))/2<R('1.000148')
    assert (iv.exp(gamma)-iv.exp(-gamma))/2<R('.01719')
    z,_,_=curved.data()
    out=[]
    for _ in range(16):
        out.append((samples(z),z))
        z=curved.step(z,power.better)
    return out
def run(extra):
    a=F(extra,1000)
    d=[1-F(1,1000)*(k+a) for k in Q]
    print('diagonal extra',float(a))
    C=cubic(a)
    T=[[q for _,q in sourceT(arm,extra)] for arm in 'AB']
    T=[max(x.b,y.b) for x,y in zip(*T)]
    u0=R('.00960804')
    u4=b4()
    initial=4*rr(-A0)*u4*root4(R('2.74')*3/R('1.6')**2)
    rows=[]
    axis_all=R(0)
    noise2=noise1=R(0);solid=R(0);kick=R(0);cubic_error=R(0)
    bsum=usum=Asum=R(0)
    print('i, RMS b, RMS nonzero, A0 RMS nonzero, A0 L4, nonzero L4, cum noise, cum nonlinear, cum static kick, cum noise kick, current axis RMS, total L4')
    for i,(V,z) in enumerate(history()):
        tmax=15-i
        axis=initial+(sq(noise2)+noise1)/sq(R(2))+solid+kick+cubic_error
        axis_all+=axis**2
        g=[(1-u**(2*i))/(1-u*u) for u in d]
        weight=[a*a*((1-u**(4*tmax))/(1-u**4)) for u,a in zip(d,A)]
        w=w4=b=b4w=e=e4=R(0)
        if i:
            w,w4=product_energy(g,rows)
            b,b4w=product_energy(mul(Ar,g),rows)
            if tmax:
                ep=mul(mul(d,d),weight)
                e,e4=product_energy(mul(ep,g),rows)
        bsum+=w*w;usum+=u0*u0;Asum+=b*b
        if tmax:
            k2,sd,k4,k8=V
            # Linear Gaussian innovation in the propagated component.
            e=sq(e**2+tmax*rr(A0*A0)*u0*u0)
            e4=sq(e4**2+tmax*rr(A0*A0)*u4*u4)
            noise2+=sigma**2*e**2
            noise1+=sigma*e
            # Cubic static part of the injected velocity (nonconstant modes).
            solid+=h*sq(sd*sum(x*x for x in T[:tmax]))
            m,v,_=prices(tuple(weight))
            assert R('.0351')>2*iv.exp(gamma)*gamma
            kick+=sigma**2*sq(m*(k2+R('.0351')*(rr(z[2][0])+rr(z[2][1])))+v*(
              sd+R('.0351')*(sq(rr(z[4][0]))+sq(rr(z[4][2])))))
            new4=product_energy(weight,[V])[1]
            # Add zero mode of the injected velocity, not in the pure cubic.
            inj4=sigma*sq(gamma)*root4(k4)
            x4=root4(R('2.74')*3/R('1.6')**2)
            solid+=sq(R(tmax))*rr(-A0)*x4*inj4
            kick+=sq(R(tmax))*rr(-A0)*sigma*root4(R(3))*inj4
            # C-a X paired against inherited and injected velocity.
            cubic_error+=h*C*(e4+sq(new4**2+tmax*rr(A0*A0)*inj4**2))
        print(i,*map(ps,(u0,w,b,b4w,w4,sq(noise2),cubic_error,solid,kick,axis,u4)),flush=True)
        rows.append(V)
        u0+=sigma*sq(rr(t.charge(z,2,1))*R('1.000148')+rr(t.charge(z,2,0))*R('.01719'))
        u4+=sigma*sq(gamma)*root4(V[2])
    noise=(sq(noise2)+noise1)/sq(R(2))
    gross=initial+noise+solid+kick+cubic_error
    print('sum b2 upper, sum nonzero b2 upper, sum A0 b_nonzero squared upper',*map(ps,(usum,bsum,Asum)))
    print('initial, noise total, nonlinear, static kick, noise kick',*map(ps,(initial,noise,cubic_error,solid,kick)))
    print('accepted radial cumulative RMS, energy',ps(gross),ps(gross**2))
    print('all radial cumulative energy by prefix',ps(axis_all))
    assert usum<R('.004071410')
    assert bsum<R('.000210142') and Asum<R('.0000034123') and gross**2<R('1.40058e-6') and axis_all<R('6.83050e-6')
    if extra==1858:assert bsum<R('.000209423') and Asum<R('.0000034031') and gross**2<R('1.29238e-6') and axis_all<R('6.34349e-6')
    return gross**2
if __name__=='__main__':
    assert __debug__
    for offset in (1500,1858):run(offset)
