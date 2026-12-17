"""Bound the clipped observable with the same radius in mean and second moment."""
import charge as z
from charge import R,sqrt,h,fees,prod,q,nu,c,fact
def bound():
    old,hit,_,change=fees()
    p=hit/R('5.9')**2
    # Hölder orders 3 for one leg and 3/2 for the complementary product.
    S=sqrt(prod(1/R(x)+v for x,v in zip(q,nu)))
    k=24
    A=2*sum(c)*S*(R(fact(3*k//2))*fact(3*k//4)**4)**(R(1)/(3*k))
    r=14
    cap=R(3)
    tail=R('2.367305')*cap/r*(1-1/R(r))**(r-1)*(A/cap)**r
    cost=change+(2*cap*p+tail)/(4*h)
    assert cost<old and cap**2*p<hit
    return cost.b,(cap**2*p).b,tail.b
def moment(drift=None,verbose=False):
    p,v,t=bound()
    m=z.total2(drift,verbose)-fees()[1]+v
    if verbose:print('cap, normalized loss, hit, tail',3,*[float(x.b) for x in (p,v,t)])
    return m.b,p
def price(stop=R('.0004406207'),drift=None,verbose=True):
    m,p=moment(drift,verbose)
    mu=stop-p
    assert mu>0
    kb=2*(mu/250)**2/m
    if verbose:print('normalized lower, second upper, KL lower',mu.a,m.b,kb.a)
    return mu.a,m.b,kb.a
if __name__=='__main__':price()
