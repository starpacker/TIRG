"""Joint camera secants. Prices apply to both the clean excursion and clipped readout."""
from secondary import *
from matched import nu
from observer_charge import bound as previous
from functools import lru_cache

def joint_gaussian(p):
    return (R(fact(2+p//2))/2)**(1/R(p))

def real_gaussian(p):
    return (R(fact(p))/(4**(p//2)*fact(p//2)))**(1/R(p))

@lru_cache(None)
def coefficient(p,noisy):
    # Three complex-mode Gaussian comparison on the norm of the whole vector.
    assert p%2==0
    m=p//2
    var=[1/R(q[i])+(nu[i] if noisy else 0) for i in J]
    B=[]
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        B.append((c[i]-c[j]-c[k])**2*var[j]*var[k]*(8*h+(4*nu[i] if noisy else 0)))
    z=R(0)
    for a0 in range(m+1):
        for a1 in range(m-a0+1):
            r=a0,a1,m-a0-a1
            coef=fact(m)*math.prod(fact(m-x) for x in r)//math.prod(fact(x) for x in r)
            z+=coef*math.prod(B[i]**r[i] for i in J)
    return z**(1/R(p))

@lru_cache(None)
def parts(p,noisy):
    assert p%4==0
    v=[8*h+(4*nu[i] if noisy else 0) for i in J]
    gradient=h*sqrt(sum(gnorm(i,3*p)**2/v[i] for i in J))
    joint=joint_gaussian(3*p)
    linear=coefficient(p,noisy)*real_gaussian(p)/2
    cost=coefficient(3*p//2,noisy)
    mixed=cost*joint/2
    grad=cost*gradient
    cubic=sum(c)*sqrt(math.prod(v))/2*((joint+gradient)/sqrt(R(3)))**3
    return linear,mixed,grad,cubic

def arc(p=20,noisy=False):
    return sum(parts(p,noisy))

def reduced(stop=110,p=20):
    if stop==CAP:return R(0)
    cap=F(stop,100)
    a0=prob(64,cap)
    a1=price(rr(c18.probability(cap)),CAP)
    return arc(p)**2*a0**(1-R(4)/p)*a1**(R(2)/p)

def option_tail(p,m):
    # Sign symmetry and E(W-k)_+^2 at the main clock.
    r=R(p)
    x=(arc(p,True)/m)**(p//2)
    def chi(u):return (1-1/u)**(u-1)/u
    z=m*chi(r)*x*x/2
    w=m*chi(r/2)*x/sqrt(R(2))
    return min((k*z+s*w).b for k,s in clock_calls())

def clip(p=20,m=R('.5')):
    from clipped import fees
    _,v,_,change=fees()
    phit=v/R('5.9')**2
    tail=option_tail(p,m)
    loss=change+(2*m*phit+tail)/(4*h)
    return loss.b,(m*m*phit).b,tail

def trial(p):
    vals=[(*clip(p,R(i)/100),i) for i in range(15,121)]
    u,v,w,j=min(vals,key=lambda t:float(t[0].b))
    return j,u,v,w

if __name__=='__main__':
    from charge import total2
    from clipped import fees
    for p in (12,16,20,24,28,32):
        print('p, clean, noisy, old clean, reduced debit',p,*[float(t.b) for t in (arc(p),arc(p,True),clean(p),reduced(110,p))],flush=True)
        m,u,v,w=trial(p)
        print('m*100, loss, hit, tail',m,*[float(t.b) for t in (u,v,w)],flush=True)

