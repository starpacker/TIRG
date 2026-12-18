"""L1 symmetric-shift control on the exceptional set. No new events."""
from receipt import *
from audit import p
from functools import lru_cache
@lru_cache(None)
def moments(j,n,bad):
    # E[1_bad gamma^a], a=n/(n-1) even, n/(2(n-1)) odd.
    k=n-1 if j==0 else 2*(n-1)
    t=F(0)
    last=F(1)
    total=F(0)
    # Discrete upper tail majorant. Convert to masses at right endpoints.
    for dt,u in p.grid():
        c=min(u,bad)
        if t:total+=(last-c)*rhs(t**n,k)
        last=c
        t+=dt
    assert t==F('.55')/32
    return total+last*rhs(t**n,k)
def price(z,b):
    a=F('.55')/32
    # 2*phi(1)<.484 and sqrt(2/pi)<.798.
    assert F('.798')**2*F('3.14159')>2
    assert F('.484')**2*F('3.14159')*sum(F(1,factorial(i)) for i in range(10))>2
    even=rhs(F('.968')**2/3,2)+a*rhs(1/(24*(1-a*a/30)),2)
    odd=F('.798')*rhs(1+(F('.484')*a)**2,2)
    print('coeff even and odd',fmt(even),fmt(odd))
    total=F(0)
    for i,r in enumerate(z):
        costs=[]
        for j,coef in [(0,even),(-1,odd)]:
            x=min(rhs(r[n][j]*moments(j,n,b[-1])**(n-1),n) for n in p.LEVELS)
            costs.append(x*coef/2)
        print('step, TV even, TV odd',i,*map(fmt,costs))
        total+=sum(costs)
    print('total TV',fmt(total))
    return total
if __name__=='__main__':
    assert __debug__
    b=pay()
    z,_,_=histories()
    price(z,b)
