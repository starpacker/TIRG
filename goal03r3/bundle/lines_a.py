"""Certified occupancy hinges for the mixture posterior. Candidate LP is not trusted."""
from folded import F,iv,rr,low,cap,cal,R,law,end,radius,forward,rebase,sys
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
design=( # u,b,h,l,active reverse tail
    (80,255,65,690,900),
    (90,255,65,700,900),
    (100,260,73,715,930),
    (110,270,75,725,1050),
    (120,275,85,750,1150),
    (130,280,85,765,1250),
    (145,285,90,775,1250),
    (160,295,95,800,1250),
    (180,310,103,850,1300),
    (205,320,115,925,1500),
    (235,330,130,1000,1800),
)
def coupling():
    # The forward and backward histories are now joined through the movie only.
    # Charge the far end of the reverse clock under this coupling explicitly.
    from itertools import product
    total=sum(F(1,1+9*sum(t*t for t in k)) for k in product(range(-3,4),repeat=3)
              if sum(t*t for t in k)<=9)
    assert total<5 and 287**2<90000 and F(2*64*9,40000)<F(1,24)
    x=((R(10)**7*R('.6'))**R('.25')-R('15.66'))/R('1.87')+R('3.99')
    assert x>21
    l=cap.x(4675)
    sd=iv.sqrt(2*l)
    pos=sd*cap.gaussian((20-l)/sd)+cap.table[4675][0]
    fee=40*(pos+iv.exp(20)*iv.sqrt(iv.exp(R(25)/8)*64*iv.exp(-R(21)**2/2)))
    assert fee<R('7e-8')
    print('movie-conditioned remote clock surcharge',fee.b)
    return F('7e-8')
def terms(N,r):
    assert law.verify()
    iv.dps=46
    out={}
    for x,y,z,p,i in design:
        u,b,h,l=F(x,100),F(y,1000),F(z,1000),F(p,10000)
        k=u-b
        grid=low.split([b,F(i)*F('.00064')])
        reverse=end(low.back(rr(k),b,rr(h),i,grid))
        fees=[F(j,1000) for j in (25,30,36,42,48,54,60,66,72,78,84,90,96,102,108,116,124,135,150,170,190,210,240)]
        a=forward(k,l,N,r,fees)
        out[u]=(1+h)*a+reverse
        print('u, reverse, total',float(u),float(reverse),float(out[u]),flush=True)
    # This last raw-K price is independently repriced by gate_fix/low.py.
    out[F('3.041501')]=F('.000013128928')
    cost=coupling()
    return {k:v+cost for k,v in out.items()}

def choice(target,fees):
    t=np.array(list(map(float,fees)))
    y=np.linspace(.25,13,5101)
    q=np.exp(-y/2)
    lam=1/(np.exp(1.37)-1)
    z=lam*np.cosh(np.minimum(y/2,1.74))
    v=np.sqrt(1+2*lam+z*z)-z
    d=1+q*q-2*q*v
    a=np.maximum(0,y[:,None]-t)
    H=a+np.expm1(-a)
    cost=np.array(list(map(float,fees.values())))
    ans=linprog(np.r_[float(target),cost]*1e6,-np.column_stack((d,H)),-y*(1-q*q),
        np.r_[0,np.ones(len(t))][None],[1],bounds=[(3.21,3.7)]+[(0,1)]*len(t))
    assert ans.success
    C=F(round(ans.x[0]*10000)+6,10000)
    w=[F(max(0,round(v*10**7)),10**7) for v in ans.x[1:]]
    j=int(np.argmax(list(map(float,w))))
    w[j]+=1-sum(w)
    return C,{k:a for k,a in zip(fees,w) if a>0}

def validate(C,w):
    assert 3<C<4 and sum(w.values())==1 and all(0<u<4 and a>=0 for u,a in w.items())
    lam=1/(iv.exp(R('1.37'))-1)
    assert 0<lam<R('.35')
    def v(x):
        z=lam*(iv.exp(x)+iv.exp(-x))/2
        return iv.sqrt(1+2*lam+z*z)-z
    z=R('.125')
    assert rr(C)*(1+(1-v(z))/((iv.exp(z)+iv.exp(-z))/2-1)) > R('.25')*(iv.exp(z)+1)/(iv.exp(z)-1)
    assert rr(C)*(1-iv.exp(-6))**2>rr(1+sum(u*a for u,a in w.items()))
    gap=R(100)
    assert 348%2==0
    pairs=[(rr(u),rr(a)) for u,a in w.items()]
    for i in range(125,6001):
        y=R(i)/500
        q=iv.exp(-y/2)
        d=1+q*q-2*q*v(min(y/2,R('1.74')))
        g=rr(C)*d-y*(1-q*q)
        for u,a in pairs:
            if y>u:g+=a*(y-u-1+iv.exp(u-y))
        gap=min(gap,g.a)
    assert gap>R(14)/(8*500**2)
    print('verified global gap on [.25,12] grid, curvature allowance',gap,R(14)/(8*500**2))
def quote(D,N,e,o):
    r=radius(e,o)
    fees=terms(N,r)
    C,w=choice(D,fees)
    print('D, coefficient, weights',float(D),C,w,flush=True)
    validate(C,w)
    b=sum(fees[k]*x for k,x in w.items())
    print('affine in D',float(C),float(b),float(C*D+b))
    rebase.guard()
    return dict(upper=C*D+b,ratio=C,fee=b,rad=r)
if __name__=='__main__':
    assert sys.argv[1:]==['--test']
    print('illustrative D,N,T4 only')
    quote(F('.0011'),F('.021'),F('.00013'),F('.00026'))
