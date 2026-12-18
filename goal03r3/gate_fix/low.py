"""A direction tails with the restored Gibbs low strikes.
Isolated from the retired 053 calendar. No statistical fee beyond gibbs_fix.
"""
from pathlib import Path
from fractions import Fraction as F
import sys
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here),str(here.parent/'gibbs_fix'),str(here.parents[1]/'goal03r18')]
import law_new as law
from law_new import iv,R,rr
import occupancy as cap
from clock import mills
iv.dps=48
def split(points):
    out=[]
    for x,y,s,r,z in law.grid:
        h=[x]+[t for t in points if x<t<y]+[y]
        for a,b in zip(h,h[1:]):
            v=(r-s)/(y-x)
            out.append((a,b,s+v*(a-x),s+v*(b-x),z))
    assert all(x<y and s>r>=0 for x,y,s,r,z in out)
    return out
def front(k,l,grid):
    total=cap.option(k,rr(l),n=6144)
    prev=R(0)
    assert l in [x for x,*_ in grid]
    for x,y,s,r,z in grid:
        if x<l:continue
        v=iv.sqrt(2*rr(y))
        t=R(z)/law.step
        assert t>v
        m=iv.exp(-rr(y))*(iv.exp(v*t)+iv.exp(-v*t))/2
        assert m>prev
        prev=m
        cost=mills(t-v,32)+mills(t+v,32)-2*m*mills(t,33)
        assert cost>0
        total+=rr(y-x)*cost+rr(s-r)*m
    assert y==F('3.008')
    return total+prev*rr(r)+cap.table[4675][0]
def back(k,b,h,D,grid):
    d=F(D)*F('.00064')
    assert b in [x for x,*_ in grid] and d in [x for x,*_ in grid]
    def W(t):
        v=rr(t-b)
        return iv.exp(k)*(iv.exp(v/h)-iv.exp(-v))
    total=cap.table[D][1]
    for x,y,s,r,z in grid:
        if b<=x<d:total+=rr(s)*(W(y)-W(x))
    return total
def price():
    assert law.verify()
    total=R(0)
    for w,u,b,h,t,i in [('.60','1.559972','.2425','.1032','.2305',930),('.40','3.041501','.3456','.1756','.3456',4675)]:
        k=R(u)-R(b)
        grid=split(sorted(set([F(b),F(t),F(i)*F('.00064')])))
        f=front(k,F(t),grid)
        g=back(k,F(b),R(h),i,grid)
        each=(1+R(h))*f+g
        print('strike, forward, reverse, combined',u,f.b,g.b,each.b,flush=True)
        total+=R(w)*each
    print('direction fee', total.b,flush=True)
    return total.b
if __name__=='__main__':assert price()<R('.000183902')
