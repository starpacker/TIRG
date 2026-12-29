"""Sixth-order and signed fifth-order Hermite tests for the original five-frame coefficient."""
from slope import g
from gram import F,peano,expint,price,lru_cache,prod
w=(48,105,50,229,226,184)
slope=F('.015297')
curvature=F('2.837')

@lru_cache(None)
def data(rates,h):
    # Ratio of leading interpolation coefficients. No product of the rates here.
    n=len(rates)
    v={k:expint(-h*k) for k in rates}
    D=[]
    for j in (1,2):
        lo=hi=0
        for k,(a,b) in v.items():
            t=p=F(k**j)
            for m,(x,y) in v.items():
                if m==k:continue
                assert (a-y)*(b-x)>0
                z=[1/(r-u) for r in(a,b) for u in(x,y)]
                z=[l*r for l in (t,p) for r in(min(z),max(z))]
                t,p=min(z),max(z)
            lo+=t;hi+=p
        assert lo*hi>0
        D.append((lo,hi))
    c=min(x/y for x in D[1]for y in D[0])
    assert c>0
    q=[sorted((-1)**(n+1)*x for x in peano(h,rates,j)) for j in (1,2)]
    return h*c,q[0][0],h*q[1][1]

def necessary(rates,a,b):
    assert a==b or (min(rates)>0 and b*max(rates)<=1)
    c,k,_=data(rates,a)
    m=data(rates,b)[2]-c*k
    assert m>0
    return (c*slope-b*curvature)/m

def cost(h):
    return sum(sum(price(i,w,4*h)) for i in (0,1))

def cover(a,b,cap,depth=0):
    fee=necessary(w,a,b)
    if fee>cap:return (1,cap/fee)
    assert depth<18,(float(a),float(b),float(cap/fee))
    m=(a+b)/2
    l,u=cover(a,m,cap,depth+1)
    r,v=cover(m,b,cap,depth+1)
    return l+r,max(u,v)

if __name__=='__main__':
    h=F('.004')
    mix=(F(105,2),F(95,2),F(-105,2),F(-95,2),120)
    for rr in [mix,w]:
        req=necessary(rr,h,h)
        print('required',len(rr),'sign',(-1)**len(rr),'lower',int(req))
        assert req>(1725000000 if len(rr)==5 else 449210000000)
    print('true sixth upper at .004',float(cost(h)))
    h=F('.00170')
    cap=cost(h)
    print('cap',float(cap),'necessary at right endpoint',float(necessary(w,h,h)))
    n,r=cover(F('.000908'),h,cap)
    print('PASS through',float(h),'intervals',n,'max price/required',float(r))
