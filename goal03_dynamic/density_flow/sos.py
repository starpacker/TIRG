"""Pointwise scalar envelope feasibility. Numerical grid diagnostic, not a proof."""
import numpy as np
import scipy.optimize as so
import scipy.sparse as sp
from itertools import product
m=2.974
k=np.sort(np.array([9*sum(t*t for t in i) for i in product(range(-3,4),repeat=3) if sum(t*t for t in i)<=9]))
V=sum(1/(m+k))
T=123-m*V
def opt(R=15,n=61,wt=1.52,A=1,B=1.2,L=6,drive=.02,verb=False,kappa=2.5,center=2,C=35,steps=16,anti=0,cross=0,extra=False):
    x=np.linspace(-R,R,n)
    h=x[1]-x[0]
    # Unknown values a and b. Bound sup I*(z), Gaussian divergence etc on cell.
    n-=1
    t=(x[1:]+x[:-1])/2
    y=t-.824
    d=1.974*t-t**3/6-m*.824
    dp=1.974-.5*t*t
    r=m+kappa
    v=sum(1/(r+k));T=123-r*v
    yy=y
    f=dp+wt*kappa/2+drive*m*y+L*C*drive**2*(t-center)**2/wt
    crs=2*drive*cross/wt
    adj=2*drive*anti*(t-center)/wt
    G=max(k[1:]/((r+k[1:])**2-r*r/A-k[1:]**2*(1 if extra else 1/B+1/L)))
    assert min((r+k[1:])**2-r*r/A-k[1:]**2*(1 if extra else 1/B+1/L))>0
    lam=wt
    # D=d'-b'. root z = (1-sqrt(1-4*G*D/wt))/(2*G/wt).
    # tangent at z0 to D->G/wt z^2 with slope q
    W=G/wt
    s=2-lam
    B0=m*y*d-(123-T)*dp+T*(f-dp)+wt*((kappa*y)*m*y-123*kappa)/2+wt*(kappa*y)**2/4
    # vars a[n+1], b[n+1], t1[n], t2[n], t3[n], y
    I,J,U=[],[],[]
    rhs=[]
    def row(r,b):
        l=len(rhs);rhs.append(b)
        for i,c in r:I.append(l);J.append(i);U.append(c)
    na=n+1
    nm=2*na
    cap=nm+3*n
    for i in range(n):
        row([(i,-r*yy[i]/2-r*v/h),(i+1,-r*yy[i]/2+r*v/h),
             (na+i,T*(crs/2-adj[i]/h)),(na+i+1,T*(crs/2+adj[i]/h)),(nm+i,A/wt),(nm+n+i,B/wt),(nm+2*n+i,T),(cap,-s)],-B0[i])
        row([(na+i,(1-adj[i])/h+crs/2),(na+i+1,-(1-adj[i])/h+crs/2)],1/(4*W)-f[i])
    ar=np.zeros(n);br=np.zeros(n);cr=np.zeros(n)
    for iter in range(steps):
        for i in range(n):
            for j,val in enumerate([ar[i],br[i]]):
                row([(j*na+i,val),(j*na+i+1,val),(nm+j*n+i,-1)],val*val)
            z=cr[i]
            q=2*W*z/max(1-2*W*z,1e-3)
            row([(na+i,q*((1-adj[i])/h+crs/2)),(na+i+1,q*(-(1-adj[i])/h+crs/2)),(nm+2*n+i,-1)],q*(z-W*z*z-f[i])-W*z*z)
        L=sp.coo_matrix((U,(I,J)),shape=(len(rhs),cap+1))
        c=np.zeros(cap+1);c[-1]=1
        res=so.linprog(c,A_ub=L,b_ub=rhs,bounds=[(-500,500)]*nm+[(0,None)]*(3*n)+[(-1,None)])
        if not res.success:return res.message
        a=res.x[:na];b=res.x[na:nm]
        ar=(a[:-1]+a[1:])/2
        br=(b[:-1]+b[1:])/2
        cr=(1-np.sqrt(np.maximum(0,1-4*W*(f+crs*br-(1-adj)*np.diff(b)/h))))/(2*W)
        if verb:print(iter,res.fun,max((B0+crs*T*br+adj*T*np.diff(b)/h-r*yy*ar+r*v*np.diff(a)/h+(A*ar**2+B*br**2)/lam+T*W*cr**2)/s),flush=True)
    if verb:
        q=-res.ineqlin.marginals[:2*n:2]
        print([(round(t[i],2),round(q[i],3),round(ar[i],2),round(br[i],2)) for i in np.argsort(-q)[:14]])
    return res.fun





if __name__=='__main__':
    import json
    items={}
    for center in [0,1.5,2]:
        for b,g in [(1.5,3.1),(1.6,2.7)]:
            items[f'{center},{b},{g}']=opt(n=61,steps=16,B=b,L=g,center=center,C=33)
    print(json.dumps(dict(status='grid pilot only',kappa=2.5,Young=1.52,C=33,
        radius=15,cells=60,rows_center_B_L=items),indent=1))
