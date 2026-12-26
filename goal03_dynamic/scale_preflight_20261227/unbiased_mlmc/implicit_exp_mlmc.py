"""Linearly exact implicit exponential Euler; nested finite-burn physical MLMC development."""
import os,sys,json,time
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'mass_tangent_development'))
from stationary_control import *
from mass_tangent import defect,kernels,G,realnoise,q,K,noise
here=Path(__file__).resolve().parent
N=len(q)
def initial(z):
    X=np.repeat((z/np.sqrt(q))[None],3,axis=0)
    X[0,:,61]+=.824;X[1,:,61]-=.824
    return X,np.zeros_like(X)
def monotone_fallback(X,H,z,dt,rho,tol):
    # Globally convergent projected residual iteration in real Fourier Hilbert space.
    # Strong monotonicity from original drift certificate at nominal rho.
    if rho<=-1:raise ValueError("mass outside contraction scope")
    a,b,c=kernels(dt);A=a/b;alpha=A.min()+1+rho
    rhs=(a*X+c*z[None])/b
    R=float(np.max(np.linalg.norm(rhs,axis=-1))/alpha)+1.
    L=float(A.max()+1+abs(rho)+K.max()+2*.02*np.sqrt(K.max()*K.sum())*R+N*R*R/2)
    # add roundoff slack to Lipschitz majorant
    L*=1.01;step=alpha/(L*L)
    def proj(Y):
        r=np.linalg.norm(Y,axis=-1);return Y*np.minimum(1.,R/np.maximum(r,1e-300))[...,None]
    Y=proj(X.copy());zeros=np.zeros_like(Y);niter=0
    while True:
        D,_=defect(Y,zeros,rho)
        res=Y-(a*X+c*z[None]+b*D)
        er=float(np.max(np.linalg.norm(res,axis=-1)))
        if er<tol:break
        Y=proj(Y-step*res/b);niter+=1
    J=H.copy()
    while True:
        _,DH=defect(Y,J,rho)
        res=J-(a*H+b*DH)
        ez=float(np.max(np.linalg.norm(res,axis=-1)))
        if ez<tol:break
        J=J-step*res/b;niter+=1
    return Y,J,niter,er,ez

def imp_step(X,H,z,dt,rho=0.,tol=2e-11,maxiter=30):
    a,b,c=kernels(dt)
    D,DH=defect(X,H,rho)
    m=a*X+b*D;Hpred=a*H+b*DH
    xp=m+c*z[None];hp=Hpred
    base=a*X+c*z[None];bh=a*H
    Y=xp.copy();J=hp.copy()
    for it in range(1,maxiter+1):
        d,dh=defect(Y,J,rho)
        Yn=base+b*d;Jn=bh+b*dh
        err=max(np.max(np.linalg.norm(Yn-Y,axis=-1)),np.max(np.linalg.norm(Jn-J,axis=-1)))
        Y,J=Yn,Jn
        if err<tol:break
    else:
        Y,J,nit,erx,erz=monotone_fallback(X,H,z,dt,rho,tol)
        return Y,J,m,Hpred,xp,nit+maxiter,erx,erz
    d,dh=defect(Y,J,rho)
    erx=float(np.max(np.linalg.norm(Y-(base+b*d),axis=-1)))
    erz=float(np.max(np.linalg.norm(J-(bh+b*dh),axis=-1)))
    assert max(erx,erz)<tol
    return Y,J,m,Hpred,xp,it,erx,erz

def increment_control(X,H,Y,J,m,Hpred,xp,dt,f0,g0,df0,dg0):
    # Centered polynomial f,g plus stationary OU coboundary. Predictor noise control
    # is exactly centered conditionally on numeric state even though Y is implicit.
    a,b,c=kernels(dt)
    before=centered(X,H);actual=centered(Y,J)
    pred=centered(xp,Hpred);cond=centered(m,Hpred,c*c)
    delta=actual-before;mart=pred-cond;dd=delta-mart
    f,g,df,dg=np.moveaxis(delta,-2,0)
    raw=(g0*f-f0*g).real/4;draw=(dg0*f+g0*df-df0*g-f0*dg).real/4
    f,g,df,dg=np.moveaxis(dd,-2,0)
    ctrlv=(g0*f-f0*g).real/4;ctrld=(dg0*f+g0*df-df0*g-f0*dg).real/4
    p0,pd0=ctrl(before);p1,pd1=ctrl(actual);pp,pdp=ctrl(pred);pc,pdc=ctrl(cond)
    co=(p1-p0-pp+pc)/4;cod=(pd1-pd0-pdp+pdc)/4
    return np.stack([raw,ctrlv,ctrlv+co,draw,ctrld,ctrld+cod],axis=0)

def process(w):
    v=merge(w)
    ev=(v[:,0]+v[:,1])/2-v[:,2];odd=(v[:,0]-v[:,1])/2
    ev[...,4]=odd[...,4]
    raw=v[:,0]
    return np.stack([raw,ev],axis=1)

def nested(seed,n=8,levels=3,baseburn=2.,incburn=1.,h0=.004):
    rng=np.random.default_rng(seed);start=time.time()
    X0=realnoise(rng,n)
    ds=np.array([h0/2**i for i in range(levels)]);fine=ds[-1];mul=np.round(ds/fine).astype(int)
    burns=np.array([baseburn+incburn*i for i in range(levels)])
    L=np.round(burns/fine).astype(int);maxL=L[-1];T=np.round(.016/fine).astype(int)
    states={};acc=[np.zeros_like(X0)for _ in range(levels)]
    af,bf,cf=kernels(fine);stat=np.zeros((levels,4));pol=[np.zeros((6,3,n,7))for _ in range(levels)]
    edges={}
    for j in range(-maxL,T):
        for i in range(levels):
            if j==-L[i]:states[i]=initial(X0)
        z=realnoise(rng,n)
        for i in states:
            acc[i]=af*acc[i]+cf*z
            if (j+1)%mul[i]:continue
            X,H=states[i];dt=ds[i];a,b,c=kernels(dt);zi=acc[i]/c;acc[i].fill(0)
            if j+1-mul[i]>=0 and (j+1-mul[i])%round(.004/fine)==0:
                edges[i]=np.moveaxis(centered(X,H),-2,0)
            Y,J,m,hp,xp,it,ex,ez=imp_step(X,H,zi,dt)
            stat[i,0]=max(stat[i,0],it);stat[i,1]=max(stat[i,1],ex);stat[i,2]=max(stat[i,2],ez);stat[i,3]=max(stat[i,3],np.max(np.linalg.norm(Y,axis=-1)))
            if j>=0:pol[i]+=increment_control(X,H,Y,J,m,hp,xp,dt,*edges[i])
            states[i]=(Y,J)
        if j<0 and (j+maxL+1)%max(1,int(1/fine))==0:print(seed,'physical burn time',round((j+1)*fine,4),'elapsed',time.time()-start,flush=True)
    V=np.stack([process(p)for p in pol],axis=0)
    W=np.concatenate([V[:1],V[1:]-V[:-1]],axis=0)
    rows=[]
    for i in range(levels):
        E=W[i];R=dict(level=i,dt=float(ds[i]),burn=float(burns[i]),mean=E.mean(axis=2).tolist(),second=np.mean(E**2,axis=2).tolist(),variance=E.var(axis=2,ddof=1).tolist())
        rows.append(R)
    out=dict(scope='original physical finite-step implicit-exponential nested burn development, exact conditional explicit-predictor martingale null, not stationary/continuum acceptance',seed=seed,n=n,levels=levels,rows=rows,iteration_stats=stat.tolist(),elapsed=time.time()-start)
    np.savez_compressed(here/f'nested_{seed}.npz',values=V,differences=W,stats=stat)
    print(json.dumps(out),flush=True);return out

if __name__=='__main__':
    out=[]
    for seed in [202612270525,202612270526]:
        out.append(nested(seed,8,3,1.,1.,.004));(here/'implicit_exp_mlmc.json').write_text(json.dumps(out,indent=2)+'\n')
