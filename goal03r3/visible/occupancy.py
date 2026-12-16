"""Disjoint integrated excess prices for the two likelihood tails."""
from reuse import *
repo=base.parent
table={int(i):(R(int(a))/10**32,R(int(b))/10**32)
       for i,a,b in csv.reader(open(repo/'research340/cost.csv'))}
def gaussian(x):
    return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)
def option(k,l,n=6144):
    sd=iv.sqrt(2*l)
    t=iv.exp(l+k)
    left=iv.log(t+iv.sqrt(t*t-1))
    assert 2*l<left and left<9
    dx=(9-left)/n
    total=R(0)
    for j in range(n):
        x=left+dx*j
        u=x+dx
        y=iv.log((iv.exp(u)+iv.exp(-u))/2)-l-k
        total+=dx*(y-1+iv.exp(-y))*(gaussian((x-2*l)/sd)+gaussian((x+2*l)/sd))/sd
    return total+2*sd*gaussian((9-2*l)/sd)*(1+2*l/(9-2*l))
def front(k,l):
    total=option(k,rr(l))
    prev=R(0)
    assert l in [x for x,*_ in cal.grid]
    for x,y,s,r,z in cal.grid:
        if x<l:continue
        v=iv.sqrt(2*rr(y))
        t=R(z)/cal.step
        assert t>v
        m=iv.exp(-rr(y))*(iv.exp(v*t)+iv.exp(-v*t))/2
        assert m>prev
        prev=m
        cost=old.mills(t-v,32)+old.mills(t+v,32)-2*m*old.mills(t,33)
        total+=rr(y-x)*cost+rr(s-r)*m
    assert y==F('3.008')
    # The last price includes an extension to infinity and a separate active tail.
    return total+prev*rr(r)+table[4675][0]
def back(k,b,h,D):
    d=F(D)*F('.00064')
    assert b in [x for x,*_ in cal.grid] and d in [x for x,*_ in cal.grid]
    def W(t):
        v=rr(t-b)
        return iv.exp(k)*(iv.exp(v/h)-iv.exp(-v))
    total=table[D][1]
    for x,y,s,r,z in cal.grid:
        if b<=x<d:total+=rr(s)*(W(y)-W(x))
    return total
def cover(w,a,d,c):
    def H(x):
        return x-1+iv.exp(-x) if x>0 else R(0)
    assert (iv.exp(R('.5'))+1)/(iv.exp(R('.5'))-1)<c
    assert c*(1-iv.exp(-R(4)))>1+w*a+(1-w)*d
    for i in range(500,4001):
        y=R(i)/500
        assert w*H(y-a)+(1-w)*H(y-d)-y*(1-iv.exp(-y))+c*(1-iv.exp(-y/2))**2>R('.000003')
def price():
    w,a,d,c=map(R,('.438413','1.559972','3.041501','4.23635'))
    cover(w,a,d,c)
    cost=R('.00185556')*c
    for r,u,b,h,t,i in [(w,a,'.2425','.1032','.2305',930),(1-w,d,'.3456','.1756','.3456',4675)]:
        k=u-R(b)
        f=front(k,F(t))
        g=back(k,F(b),R(h),i)
        print('front back',f.b,g.b)
        cost+=r*((1+R(h))*f+g)
    print('direction A',cost.b)
    return cost
if __name__=='__main__':price()

