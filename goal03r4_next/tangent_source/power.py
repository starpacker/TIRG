"""Optional Hölder threshold refinement of the adaptive-clock moment layer."""
from curved import *
import curved
@lru_cache(None)
def hinges(n,k):
    # H = <((gamma/B - threshold)_+)^p>^(1/p), p=k/(k-n)
    # Compact upper CDF table. The first available action tail is D>.12.
    rows=[]
    for d in range(12,55):
        t=F(d,55)
        v=F(0);x=F(0)
        for w,p in grid():
            y=x+w/B
            if y>t:
                high=rt((y-t)**k,k-n)
                low=max(F(0),rt(max(x-t,F(0))**k,k-n)-F(1,S))
                v+=p*(high-low)
            x=y
        rows.append((integer(t),integer(rt(v**(k-n),k))))
    return rows
def better(z,n,j):
    bill=ramp(z,n,j)
    for k in LEVELS:
        if k<=n:continue
        a,h=divmod(j*k,n)
        x=z[k][a]**(n-h)
        if h:x*=z[k][a+1]**h
        m=integer(z[n][j])
        q=integer(rt(x,k))
        c=min(t*m+l*q for t,l in hinges(n,k))
        bill[0]=min(bill[0],c)
    return bill
def main():
    x=verify(better)
    assert x<F('.000170487984810') and rt(x)<F('.013057105')
if __name__=='__main__':
    assert __debug__
    main()
