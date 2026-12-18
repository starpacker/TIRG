"""A positive polynomial density on every path, including unbounded clocks."""
from intervals import iv,R,rr,F,grid,levels,active,passive,large
import math,sys
def cost(a,r):
    # For |beta| <= r, restrict the entropy argument to levels with slopes above r^2.
    assert isinstance(r,F)
    e=R(0)
    for i,t in enumerate(grid[1:],1):
        if t>a:break
        dt=t-grid[i-1]
        dc=F(levels[i]-levels[i-1],10)
        if dc<=r*r*dt:break
        e+=(iv.sqrt(rr(dc))-rr(r)*iv.sqrt(R(dt)))**2
    return e
def one(a,b,n,c,emit=False):
    # Rational proposals only. The complex circle and entropy bound are interval priced.
    def proxy(r):
        s=(r*r-1)*b/2-2*n*math.log(r)-math.log(r*r-1)
        for i,t in enumerate(grid[1:],1):
            if t>a:break
            u=math.sqrt((levels[i]-levels[i-1])/10)-r*math.sqrt(t-grid[i-1])
            s-=max(u,0)**2
        return s
    rg=range(101,101+int(100*math.sqrt(2*n/b)))
    idx=min(rg,key=lambda k:proxy(k/100))
    t=F(idx,100)
    r=rr(t)
    val=iv.exp((r*r-1)*b/2-cost(a,t))/(r*r-1)/r**(2*n)
    v=val+2*iv.sqrt(val*iv.exp(-R(c[a])/1000))
    if emit:print('bucket radius, log10 squared and L1',a,b,idx,float(iv.log10(val).b),float(iv.log10(v).b))
    return v
def total(n,c,show=False):
    body=sum(one(a,b,n,c,show) for a,b in zip(grid,grid[1:]))
    far=(n+2)*iv.exp(-R(c[330])/1000)
    if show:print('degree, body, far, per-side L1',n,float(body.b),float(far.b),float((body+far).b))
    return body+far
def verify(full=True):
    assert __debug__
    if full:passive()
    c=active()
    tail=large()
    for t in grid:
        z=cost(t,F(1))
        if t:assert z>R(c[t])/1000
    for n in (260,300,340,380,420,460):print('design',n,float(total(n,c).b))
    lo,hi=140,465
    while lo+1<hi:
        n=(lo+hi)//2
        if total(n,c)<R('1e-69'):hi=n
        else:lo=n
    degree=5*((hi+4)//5)
    d=total(degree,c,True)
    print('first candidate from bisection, chosen root index, density index',hi,degree,2*degree)
    e=(iv.exp(122)+122)*d
    u=e+tail+iv.exp(-122)
    print('error on lower and upper',e.b,u.b)
    print('Q transfer, residual transfer', (d*3).b,(d*6).b)
    assert d<R('1e-69') and u<R('3e-16')
    return degree
if __name__=='__main__':verify('--short' not in sys.argv)
