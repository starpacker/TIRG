"""Scalar stop-loss support. Inputs are from the conditional prior, not new samples."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from window_action import R,iv,h,sqrt,hyper,rr,prices,polynomial,fourth,F
from normal import cdf,step
from functools import lru_cache
from math import comb
l=R('.043')
k=R('1.07')
c=R('.042764')
L0=R('.025')
a=R('.28')
b=R('.50')
coeff=list(map(R,('.000955','.037','.311','.117')))
def tail(v):
    i=int(float(v.mid)*step)
    assert abs(i)<18*step-5 and R(i-3)/step<v and R(i+3)/step>v
    return R([cdf(i+3).a,cdf(i-3).b])
def moment(t):
    alpha=1+(t*t-c)/2
    K=k*iv.exp(l)
    x,y=(alpha+t)/2,(alpha-t)/2
    assert x>0 and y>0
    z=K*K-4*x*y
    if z<0:
        X=[iv.exp(l*j*j) for j in range(-2,3)]
    else:
        assert z>0
        w=sqrt(z)
        low=iv.log(2*y/(K+w))
        high=iv.log((K+w)/(2*x))
        v=sqrt(2*l)
        X=[iv.exp(l*j*j)*(tail((2*l*j-low)/v)+tail((high-2*l*j)/v)) for j in range(-2,3)]
    n,m,u,p,q=X
    r=iv.exp(-2*l)
    value=r*(x*x*q+y*y*n+(2*x*y+K*K)*u-2*K*(x*p+y*m))
    ps=r*(x*q+y*u-K*p)
    ng=r*(x*u+y*n-K*m)
    return value,ps+ng,ps-ng
def line(t):
    return sum(v*t**(2*i) for i,v in enumerate(coeff))
def curve(t):
    return sum(v*2*i*(2*i-1)*t**(2*i-2) for i,v in enumerate(coeff) if i>0)
def far(t):
    # For v=u^2>=t^2, the positive part has no clipping. Check coefficients
    # after shifting to v−t^2 by exact Taylor expansion at t^2.
    z=t*t
    C,S=hyper(l)
    m=1+(z-c)/2
    assert m*m-z>(k*iv.exp(l))**2 and m>1
    e=2*(C*m-k)-L0
    cost=[C*m*m+S*z-2*k*m+k*k+a*e*e+4*b*S*S*z,
          C*m+S-k+2*a*e*C+4*b*S*S,
          C/4+a*C*C,R(0)]
    delta=[sum(v*comb(i,j)*z**(i-j) for i,v in enumerate(coeff) if i>=j)-w for j,w in enumerate(cost)]
    print('far coefficients',*[float(q.a) for q in delta],flush=True)
    assert all(q>0 for q in delta)
@lru_cache(None)
def verify():
    iv.dps=44
    end=R('1.25')
    far(end)
    grid=[(R(0),end)]
    cache={}
    def one(t):
        # Exact interval endpoints. No decimal-key rounding.
        z=t._mpi_
        if z not in cache:cache[z]=moment(t)
        return cache[z]
    done=0
    margin=R(100)
    while grid:
        x,y=grid.pop()
        X,U,Q=one(x);Y,V,T=one(y)
        worst=a*max(((U-L0)**2).b,((V-L0)**2).b)+b*(T*T).b
        gap=min((line(x)-X).a,(line(y)-Y).a)-curve(y)*(y-x)**2/8-worst
        if gap>0:
            done+=1
            margin=min(margin,gap.a)
        else:
            assert y-x>R('1e-6'),(x,y,gap)
            z=(x+y)/2
            grid.extend(((x,z),(z,y)))
    print('interval count, min verified margin',done,float(margin))
    return True
def occupation():
    rows,_=prices()
    # The proxy used below has e0=1+(u^2-c)/2.  polynomial(1) uses
    # 1+(u^2-c/2)/2, larger everywhere; every fourth-moment coefficient
    # after symmetric Gaussian integration is nonnegative.
    m=polynomial(R(1))
    costs=[]
    for (x,q),(y,v) in zip(rows,rows[1:]):
        costs.append(sqrt(rr(y-x)*fourth(rr(y),m)*rr(q-v)))
    costs[-1]+=costs[-1]*rr(rows[-1][1]/(2*(rows[-2][1]-rows[-1][1])))
    j=next(i for i,(x,_) in enumerate(rows) if x==F('.043'))
    assert rows[j][0]==F('.043') and rows[-1][0]==F('.225')
    return sum(costs[j:])
def radius(N):
    assert verify()
    de=R('.001375')+sqrt(R('.01569')**2*R('.007452')/4+R('.00587')/576)
    do=sqrt(R('.004655')/36+R('.03138')**2*c/4)
    J=occupation()
    z=R('.6')
    u,v=hyper(l)
    U,V=hyper(R('.225'))
    A=u+1/(4*a)+(1+1/z)*(U-u)
    B=v+1/(4*b)+(1+1/z)*(V-v)
    # The true E u^2 is unknown but confined to [0,c].
    offset=max(R(0),(c*(L0/2+A*c/4-coeff[1])).b)
    regular=sum(m*x for m,x in zip((R(1),c,R('.007452'),R('.004655')),coeff))
    def fee(i,n):
        return A*(de+N*(i+1)/n)**2+B*(do+N*sqrt(1-(R(i)/n)**2))**2
    res=max(fee(i,512).b for i in range(512))
    unit=regular+offset+2*(1+z)*J+res
    print('J, static, penalty, hidden correction, e/o remainder, radius',*[float(x.b) for x in (J,regular,2*(1+z)*J,offset,res,sqrt(unit))])
    return sqrt(unit).b
if __name__=='__main__':radius(R('.023057585'))
