"""Pointwise scalar envelope feasibility. Numerical grid diagnostic, not a proof."""
import numpy as np
import scipy.optimize as so
import scipy.sparse as sp
from itertools import product
m=2.974
k=np.sort(np.array([9*sum(t*t for t in i) for i in product(range(-3,4),repeat=3) if sum(t*t for t in i)<=9]))
V=sum(1/(m+k))
T=123-m*V
def opt(R=15,n=71,wt=1.52,drive=.02,kappa=2.5,C=1029,M=3,mult=1.4,p0=.7,step=1):
    A=B=1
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
    f=dp+wt*kappa/2+drive*m*y+C*drive**2*mult*np.maximum(0,np.abs(t-p0)-M)**2/wt
    crs=2*drive/wt
    G=max(k[1:]/((r+k[1:])**2-r*r/A-k[1:]**2/B))
    lam=wt
    # Complete the drift square with the shifted comparison precision.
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
    from scipy.linalg import eigh_tridiagonal
    up=round(400/step)
    u=np.arange(1,up,dtype=float)*step
    Gg=u*u
    loss=drive**2/wt*Gg**2*(1-mult*np.maximum(0,1-9.8*M/u)**5)
    edge=(2*T/3)**2/(4*W*step**2)
    aa=(2*T-Gg)/(4*W)-2*edge+loss
    ab=np.full(up-2,edge)
    ss=[]
    for t0 in np.r_[-150,-120,-90,-70,-50,-35,-25,-20,-15,-10,-8,-6,-5,-4,-3,np.arange(-2.5,6,.25)]:
        z,yz=eigh_tridiagonal(aa+t0*Gg,ab,select='i',select_range=(up-2,up-2))
        dg=Gg@yz[:,0]**2
        ss.append((dg/T-1,(z[0]-dg*t0)/T))
    for i in range(n):
        row([(i,-r*yy[i]/2-r*v/h),(i+1,-r*yy[i]/2+r*v/h),
             (na+i,crs*T/2),(na+i+1,crs*T/2),(nm+i,A/wt),(nm+n+i,B/wt),(nm+2*n+i,T),(cap,-s)],-B0[i])
        for q,h0 in ss:
            row([(na+i,q*(1/h+crs/2)),(na+i+1,q*(-1/h+crs/2)),(nm+2*n+i,-1)],-q*f[i]-h0)
    ar=np.zeros(n);br=np.zeros(n)
    for iter in range(17):
        for i in range(n):
            for j,val in enumerate([ar[i],br[i]]):
                row([(j*na+i,val),(j*na+i+1,val),(nm+j*n+i,-1)],val*val)
        L=sp.coo_matrix((U,(I,J)),shape=(len(rhs),cap+1))
        c=np.zeros(cap+1);c[-1]=1
        res=so.linprog(c,A_ub=L,b_ub=rhs,bounds=[(-500,500)]*nm+[(0,None)]*(3*n)+[(-1,None)])
        if not res.success:return res.message
        a=res.x[:na];b=res.x[na:nm]
        ar=(a[:-1]+a[1:])/2
        br=(b[:-1]+b[1:])/2
    return res.fun
def run():
    results={}
    for C,M in [(0,3),(100,3),(243,3),(500,3),(1029,3),(1029,4)]:
        results[f'{C},{M}']=opt(C=C,M=M)
    return dict(scope='Finite-grid pilot, no certified I. Only C=1029 justified.',
                kappa=2.5,Young=1.52,multiplier=1.4,shift=.7,
                x_interval=[-15,15],cells=70,radial_step=1,radial_limit=400,
                tests_C_M=results)
if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=1))
