"""Mass lost at the physical action stop is paid at bounded camera amplitude."""
import matched as m
from observer import passive,prob
from matched import R,sqrt,F,fact,prod,nu,q,c,h
from functools import lru_cache
@lru_cache(None)
def fees():
    cap=F('2.24')
    p=prob(64,cap)
    assert p<R('2.638e-9')
    # passive returns the endpoint price and the change of the one-step kernel
    change=sum(passive(i,cap,120 if i<60 else 108)[1] for i in (48,52,56,60))/16
    B=R('5.9')
    k=26
    r=R(k)*7/12
    s=prod(1/R(q[i])+nu[i] for i in range(3))
    A=2*sum(c)*sqrt(s)*R(fact(3*k//2))**(R(1)/k)
    tail=B*R('2.367305')/r*(1-1/r)**(r-1)*(A/B)**r
    loss=change+(2*B*p+tail)/(4*h)
    return loss,B*B*p,tail,change
def price(verbose=False):
    old=m.last(['.474314','.455066','.435090'],['.549428','.549526','.550011'],False)
    loss,hit,tail,change=fees()
    mu=R('.0004406207')-loss
    M=old-R('.000011556')+hit
    lower=2*(4*h*mu)**2/M
    if verbose:
        print('kernel change, raw tail, mean correction, second hit',*[float(x.b) for x in (change,tail,loss,hit)])
        print('normalized lower, second upper, KL lower',*[float(x) for x in (mu.a,M.b,lower.a)])
    return loss,M,lower
if __name__=='__main__':price(True)
