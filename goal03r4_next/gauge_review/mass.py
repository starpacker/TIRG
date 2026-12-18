"""Independent finite entropy, retained mass, convex envelope and row range checks."""
from entropy import *
from assemble import dual
def test_group():
    # Complete J-bit sign action. A low-leg latent bit is shared by all high legs.
    z=np.array(list(product((-1,1),repeat=12)))
    w=np.array([1,2,7,13,29,31,47,53,79,83,97,101],float)
    w=w/w.max()*.84
    for hidden in (-1,1):
        scores=np.prod(1+hidden*w*z,axis=1)
        assert abs(scores.mean()-1)<1e-14
    same=np.mean(np.prod(1+np.array([-1,1])[:,None]*w,axis=1))
    assert same>1
    print('full sign averaging and the single-flip counterexample',scores.mean(),same)
def zero(x):
    return x*mp.log(x) if x else mp.mpf('0')
def K(z,u):
    return zero(z)-z*mp.log(u)-z+u
def support(u,m,P):
    # The concave stationary point, if it exists, is on branch -1.
    a=-2*P*u*mp.exp(-m-2*P*u)
    best=u-m*u-P*u*u
    if a>=-1/mp.e:
        t=-mp.lambertw(a,-1).real/(2*P)
        best=max(best,K(t,u)+m*(t-u)-P*(t-u)**2)
    return best
def upper():
    P=mp.mpf('2.2')
    v=np.array([(u,m) for u in [.25,.3,1.,4.,7.,12.] for m in np.arange(-9,27,.5)])
    y=dual(v[:,0],v[:,1],2.2)
    offsets=[float(mp.mpf(z)-support(mp.mpf(u),mp.mpf(m),P)) for z,(u,m) in zip(y,v)]
    assert min(offsets)>-1e-12 and max(offsets)<5e-10
    print('dual comparisons, min/max excess over Lambert W',len(y),min(offsets),max(offsets))
def measure():
    alpha=1-(mp.mpf('.992'))**16
    beta=alpha*mp.mpf('.00175')/mp.mpf('.008')
    P=mp.mpf('2.2');ceiling=mp.mpf('8.32')
    gap=mp.inf
    n=0;dropped=0
    for j in range(9):
        W=[mp.exp(-mp.mpf(z)/5) for z in (2,j,j+2,1)]
        W=[z/sum(W) for z in W]
        # Non-normalized comparison, trial, and a normalized true density.
        y=[mp.mpf(i+j+1)**2 for i in [1,3,9,0]]
        y=[z/sum(w*v for w,v in zip(W,y)) for z in y]
        u=[mp.mpf(x) for x in ('.25','7.2','1.1','12')]
        q=[mp.exp(z) for z in ((-11,-22,-14,-19) if j%2 else (-4,-23+j,3,-1))]
        s=[x+mp.mpf('.000001') for x in q]
        v=sum(x*w for x,w in zip(u,W))
        l=mp.log(v/sum(x*w for x,w in zip(q,W)))
        ell=[mp.log(4*w*x/v) for w,x in zip(W,u)]
        L=[(1-alpha)*l+alpha*mp.log(x/t)+beta*max(-8,z) for x,t,z in zip(u,q,ell)]
        select=[]
        for x,z in zip(u,L):
            a=x*(z-1)+(1+beta)*support(x,z/(1+beta),P)
            b=(ceiling+beta)*x+ceiling**2/(4*P*(1+beta))
            select.append(a<=b)
        dropped+=sum(not x for x in select)
        m=sum(x*w for x,w in zip(s,W))
        for keep in product((False,True),repeat=4):
            mass=[w*z*k for w,z,k in zip(W,y,keep)]
            p=sum(mass)
            I=zero(p)-p*mp.log(m)
            C=J=0
            if p:
                C=sum(z*(mp.log(z/p)-mp.log(t*w/m)) for z,t,w in zip(mass,s,W) if z)
                J=sum(z*mp.log(4*z/p) for z in mass if z)
            # Exact mass correction on the quotient, before clipping at -8.
            J0=sum(K(z,w*x)+z*b for z,w,x,b in zip(mass,W,u,ell))
            assert abs(J0-J-K(p,v))<mp.mpf('1e-60')
            core=I+alpha*C+beta*J-p+ceiling*(1-p)
            upper=0;charge=0
            for w,x,z,t,k in zip(W,u,y,L,keep):
                if k:
                    upper+=w*((1+beta)*K(z,x)+z*t-x)
                    charge+=w*(x*(t-1)+(1+beta)*support(x,t/(1+beta),P))
                else:
                    upper+=w*(beta*x+ceiling*z)
                    charge+=w*((ceiling+beta)*x+ceiling**2/(4*P*(1+beta)))
                charge+=w*P*(1+beta)*(z-x)**2
            gap=min(gap,upper-core,charge-upper)
            n+=1
    assert gap>=-mp.mpf('1e-55') and dropped>0
    print('unnormalized masks, prior omissions, minimum slack',n,dropped,float(gap))
def ranges():
    iv.dps=45
    r=iv.mpf
    a=r('.008');b=r('.00175')
    A=1-(1-a)**16;B=A*b/a
    assert r('.4119')<3*iv.log(3)/8 and A+B<1
    assert 12*iv.log(2)<r('8.32') and 15+12*iv.log(2)<24
    assert iv.log(512)-2*r('2.2')*(128-12)+(24+iv.log(12)+B*iv.log(4))/(1+B)<0
    mx=r(0)
    # Complete every cell by explicit time-dependent nonnegative costs.
    fees=[]
    for j in range(16):
        s=(1-a)**j
        fees.append(((1-s+a*s/2).b,((1-s)*b/a+b*s/2).b,s.b))
    pre=(r('8.32')+B)*12+r('8.32')**2/(4*r('2.2')*(1+B))
    for i in range(1800):
        x=r(i)/300
        y=x+1/r(300)
        w=iv.exp(r('.3')*y*y-x**4/24)
        D=(r('.44')*y**3+r('17.5'))**2/4000
        J=(r('.44')*y**3+15)**2/4000
        full=max(r('.035'),D.b)
        total=r(0)
        for u,v,z in fees:
            k=u*D+v*J+z*full
            total+=k*(9+15*k)
        mx=max(mx,(w*(pre+total)+8*iv.exp(r('.54'))).b)
    assert mx<233 and 12+r('.6')*6**2-6**4/r(6)<0
    print('row upper over all static centers',mx)
if __name__=='__main__':
    assert __debug__
    mp.dps=78
    test_group()
    upper()
    measure()
    ranges()
