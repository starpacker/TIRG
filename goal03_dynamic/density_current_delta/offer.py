"""Floating proposals; only the separate exact Bernstein verifier is a certificate."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.special import comb
from itertools import product
from pathlib import Path
import sys,json
home=Path(__file__).resolve().parent
k=np.sort(np.array([9*sum(t*t for t in i) for i in product(range(-3,4),repeat=3) if sum(t*t for t in i)<=9]))
def elevations(n):
    i,j=np.ogrid[:5,:n+1]
    return comb(n,j)*comb(4-n,i-j)/comb(4,i)
E=elevations(2)
P=np.linspace(0,1,5)
V=np.linalg.inv(np.array([[comb(4,j)*t**j*(1-t)**(4-j) for j in range(5)] for t in P]))
def trial(w,shell,coef,n=120,radius=15,kappa=2.5,lam=1.52,b=1.5,L=3.1,center=1.5,iter_max=22,desired=0.,verbose=True,corr=0.,mu0=1.):
    M=2.974
    r=M+kappa
    h=2*radius/n
    nodes=np.linspace(-radius,radius,n+1)
    x=nodes[:-1,None]+P*h
    y=x-.824
    yr=y*kappa
    q=M+k
    t=np.sqrt(1.-4*w*k/(lam*q*q)-coef*(k==shell))
    S=sum(t/(r+k))
    T=sum(t*k/(r+k))
    shift=lam/2*sum(kappa-t*(r+k-t*q))
    trace=-.16*T+sum((4*w*k/q**2)*(1-t*q/(k+r))*(-.04*k*M/(2*q+M)))
    V0=mu0/b-corr*corr
    assert V0>0 and mu0<=1
    h1,h2,h3=1/(b*V0),-corr/V0,mu0/V0
    R=k[1:]
    den0=h1*h3-h2*h2
    psi=(r**2*h3-2*r*R*h2+R**2*h1)/den0
    bound=((R+r)**2-psi-R*R/L)/R
    assert min(bound)>0
    D=np.max(1/bound)
    W=D/lam
    d=1.974*x-x**3/6-M*.824
    dp=1.974-.5*x*x
    const=(trace*y+M*y*d-123*dp+lam*kappa/2*(M*y*y-123)+lam*yr*yr/4+shift)@V.T
    v=(w+dp+lam*kappa/2+.02*M*y+.16*y+35*L*.0004*(x-center)**2/lam)@V.T
    Q=np.array([(1-P)**2,2*P*(1-P),P**2]).T
    DQ=V@np.array([-2*(1-P),2-4*P,2*P]).T/h
    A=-r*np.einsum('ij,nj,jk->nik',V,y,Q)+r*S*DQ
    g=np.arange(n)[:,None]*2+np.arange(3)
    m=2*n+1
    def objective(theta,mu,grad=True):
        aa=theta[:m][g];zz=theta[m:2*m][g]
        va=aa[:,None,:];vz=zz[:,None,:]
        diff=zz@DQ.T
        u=v-diff
        disc=1-4*W*u
        if disc.min()<=0:return None
        den=np.sqrt(disc)
        phi=2*u/(1+den)
        value=(const+np.einsum('ijk,ik->ij',A,aa)+T*(diff+phi)+((h1*aa*aa+2*h2*aa*zz+h3*zz*zz)@E.T)/lam)/(2-lam)
        gap=theta[-1]-value
        if gap.min()<=0:return None
        obj=theta[-1]-mu*np.log(gap).sum()
        if not grad:return obj
        phi1=1/den
        ca=A+2*E[None,:,:]*(h1*va+h2*vz)/lam
        cb=T*(1-phi1[:,:,None])*DQ+2*E[None,:,:]*(h2*va+h3*vz)/lam
        vec=np.concatenate([ca/(2-lam),cb/(2-lam),-np.ones_like(ca[:,:,:1])],axis=2)
        ix=np.column_stack((g,g+m,np.full(n,2*m)))
        alpha=mu/gap
        dot=np.einsum('nq,nqr->nr',alpha,vec)
        grad=np.bincount(ix.ravel(),dot.ravel(),minlength=2*m+1)
        grad[-1]+=1
        G=np.einsum('nq,nqi,nqj->nij',alpha/gap,vec,vec)
        d2=2*W*T/((2-lam)*den**3)
        G[:,3:6,3:6]+=np.einsum('nq,qi,qj->nij',alpha*d2,DQ,DQ)
        G[:,range(6),range(6)]+=alpha@np.column_stack((h1*E,h3*E))*2/(lam*(2-lam))
        cross=alpha@E*(2*h2/(lam*(2-lam)))
        G[:,range(3),range(3,6)]+=cross
        G[:,range(3,6),range(3)]+=cross
        row=np.broadcast_to(ix[:,:,None],G.shape)
        col=np.broadcast_to(ix[:,None,:],G.shape)
        mat=sp.coo_matrix((G.ravel(),(row.ravel(),col.ravel())),shape=(2*m+1,2*m+1)).tocsc()
        delta=np.zeros_like(theta)
        delta[free]=-spsolve(mat[free,:][:,free],grad[free])
        return obj,float(value.max()),delta,grad@delta
    theta=np.zeros(2*m+1)
    free=np.ones_like(theta,dtype=bool)
    free[[0,m-1,m,2*m-1]]=False
    assert W>0 and lam<2
    slope=max(0.,v.max()-1/(4*W)+.3)
    tgrid=np.linspace(-radius,radius,m)
    theta[m:2*m]=slope*tgrid*(1-(tgrid/radius)**2)
    theta[-1]=10000
    best=1e9
    for mu in [10000/(n*5)*.35**j for j in range(iter_max)]:
        for inner in range(100):
            obj,cap,delta,slope=objective(theta,mu)
            if cap<best:best=cap;candidate=theta.copy()
            if slope>-max(1e-9,.01*mu):break
            step=1.
            while step>1e-12:
                cost=objective(theta+step*delta,mu,False)
                if cost is not None and cost<obj+.05*step*slope:break
                step*=.5
            theta+=step*delta
        if verbose:print(mu,best,theta[-1],inner,flush=True,file=sys.stderr)
        if best<desired or mu<1.e-7:break
    a=candidate[:m];z=candidate[m:2*m]
    t=theta[-1]
    digits=10**9
    return dict(n=n,w=str(w),shell=shell,coef=str(coef),radius=radius,kappa=str(kappa),lam=str(lam),b=str(b),L=str(L),center=str(center),
                corr=str(corr),mu0=str(mu0),scale=digits,a=list(map(round,a*digits)),B=list(map(round,z*digits))),best,t

if __name__=='__main__':
    args=json.loads((home.parent/'density_compensate'/'choice.json').read_bytes())
    for k1 in ("action","weight","charge"):del args[k1]
    args['center']=.824
    case='2'if '--new'in sys.argv else ''
    if case:args.update(kappa=2.61758324,b=2.45331337/1.45331337,L=2.45331337,corr=-.2208366,lam=1.215)
    p,a,b=trial(1.35 if case else .9,0,0,n=360 if case else 320,verbose=False,**args)
    print(a,b,a*(2-float(p["lam"])))
    if "--store"in sys.argv:
        with (home/("spline"+case+".json")).open("x",encoding="ascii")as fp:json.dump(p,fp,indent=1);fp.write("\n")
