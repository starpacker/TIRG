"""Pay static residual products on simultaneous field-sign orbits."""
from old import *
from functools import lru_cache
cols=list(map(R,['.313569','.280129','.205248','.224360','.213677','.174759',
                 '.474314','.455066','.435090','.442078','.437598','.431617',
                 '.069011','.084499','.119186','.060006','.072495','.094867',
                 '.549428','.549526','.550011','.549408','.549471','.549678']))
d2,d02,d4,d04,g2,g02,g4,g04=[cols[i:i+3] for i in range(0,24,3)]
@lru_cache(None)
def support(i,c):
    t,a,res,mu=conditioned.moments(i)
    B=rr(c)
    alpha=t*t/8-t/2
    rem=[(1-B)*alpha,R(0),(1-B)*a/2,1/R(6),1/R(24)]
    error=res+sq(conditioned.m(conditioned.sqpoly(rem),mu))
    # B(x)=b + a u + w u^2. Only its square's even part survives.
    b=1+B*alpha
    w=B*a/2
    delta=[R(0),R(0),a*a+2*b*w,R(0),w*w]
    price=sq(conditioned.m(conditioned.sqpoly(delta),mu))
    return b*b,price,error
def new(d,radius,verbose=False):
    z=iv.exp(rr(d)/32)
    rows=[]
    for j,r,H,K in old.costs():
        for n in range(48,64,4):
            i=n+r+1
            lag=j-r-1
            v=radius(i)
            pieces=[]
            for c in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
                b2,p,e=support(i,c)
                a=0
                for k in range(3):
                    C,E=old.leg(k,j,r)
                    def weight(x,y):return sq(b2*x[k]**2+p*y[k]**2)
                    a+=C*g02[k]*weight(d2,d4)+E*g2[k]*weight(d02,d04)
                pieces.append((sq(z**lag)*(a/16000+H*(e+v))).b)
            if verbose:display('lag choice',j,r,n,*(x*10**6 for x in pieces))
            rows.append(min(pieces))
    return sum(rows).b
if __name__=='__main__':
    assert __debug__
    iv.dps=43
    for d in ('1','.9','.8','1.3'):
        rd=radii(d)
        display('D',d,'new',new(d,rd,d=='1'),'original incl constant',prior.static_price(d,rd)+R('.000069701'))
    prior.rebase.guard()
