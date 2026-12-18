"""A single index, with uniformly bounded segment norm. No trajectory integration."""
from intervals import grid,levels,R,F,iv,rr,large,passive,active
from circle import cost
import math,sys
def band(a,b,n):
    def proposal(r):
        s=(r*r-1)*b-(n+1)*math.log(r)
        for i,t in enumerate(grid[1:],1):
            if t>a:break
            s-=max(0,math.sqrt((levels[i]-levels[i-1])/10)-r*math.sqrt(t-grid[i-1]))**2
        return s
    k=min(range(100,101+int(100*math.sqrt((n+1)/(2*b)))),key=lambda x:proposal(x/100))
    r=F(k,100)
    v=2*iv.exp(rr((r*r-1)*b)-cost(a,r))*rr(r**(-n-1))
    return v,k
def price(n,c,show):
    d=2*iv.exp(-R(c[330])/1000)
    ks=[]
    for a,b in zip(grid,grid[1:]):
        v,k=band(a,b,n)
        d+=v
        ks.append(k)
    if show:print('radii times 100',n,*ks)
    print('degree, per-orientation L1',n,d.b)
    return d
def verify(full=True):
    assert __debug__
    if full:passive()
    c=active()
    T=large()+iv.exp(-122)
    for n in (32,48,54,64,75,95,1000):
        d=price(n,c,n>=64)
        if n==64:assert 6*d<R('5e-15')
        if n%2:
            print('upper one-sided transfer only',(T+123*d).b)
            if n==95:assert T+123*d<R('2e-16')
    assert d<R('1.2e-70')
    a=(122+iv.exp(122))*d
    print('lower and upper transfer',a.b,(T+a).b)
    assert a<R('1.2e-17') and T+a<R('2e-16')
if __name__=='__main__':verify('--short' not in sys.argv)
