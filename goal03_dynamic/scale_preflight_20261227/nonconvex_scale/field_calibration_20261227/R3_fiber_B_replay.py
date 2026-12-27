"""Development-only B conditional-null control on existing frozen base path.
No new physical trajectories. Trains on old roots964/965 and tests a fixed
20-movie subset per validation chain, roots966/967, both step levels.
"""
from field_weak_combined_known_base import *
from R3_matched_weak_witness_development import MODES,NOISE,SEL
from camera_bounded_closure_witness import witness
from paired_detector_weak_score import lscore
from pathlib import Path
import numpy as np,json
SEL_B=SEL['B'];modesB=[MODES[i]for i in SEL_B];nu=NOISE[SEL_B];T0=24.;PREF=.064;L=.016
def real(a):return np.concatenate([a.real.reshape(*a.shape[:-2],-1),a.imag.reshape(*a.shape[:-2],-1)],axis=-1)
def get(root,seed,lev):
    with np.load(Path(root)/str(seed)/'receipt.npz',allow_pickle=False)as z:
        X=z['X'];F=z['F'];E=z['eta'];S=z['starts'];meta=json.loads(str(z['meta']))
    f=S[:,None]+np.arange(5)[None,:]
    x=X[lev,f].transpose(0,2,1,3)[...,SEL_B];e=E[...,SEL_B]
    vm=F[lev,0,0,f].transpose(0,2,1,3)[...,SEL_B];vp=F[lev,1,0,f].transpose(0,2,1,3)[...,SEL_B]
    return x+e,e,vm-vp,S,meta
def features(y,wh):
    x=y@wh;d=x.shape[-1];ii,jj=np.triu_indices(d);q=x[...,ii]*x[...,jj]-(ii==jj)
    return np.concatenate([np.ones((*x.shape[:-1],1)),q],axis=-1)
def fit(root):
    ys=[];vs=[]
    for seed in [202612270964,202612270965]:
        y,e,v,s,m=get(root,seed,1);ys.append(real(y).reshape(-1,30));vs.append(real(v).reshape(-1,30))
    Y=np.concatenate(ys);V=np.concatenate(vs)
    Q=Y.T@Y/len(Y);q,U=np.linalg.eigh(Q);wh=(U/np.sqrt(q+1e-6*np.trace(Q)/len(Q)))@U.T
    F=features(Y,wh);G=F.T@F/len(F);ridge=.1*np.trace(G)/len(G);W=np.linalg.solve(G+ridge*np.eye(len(G)),F.T@V/len(F))
    return wh,W,ridge,float(np.mean((F@W-V)**2))
def reference(h,r):
    n0=round(PREF/h);ds=round(.004/h);N=n0+4*ds
    K=np.array([9*sum(x*x for x in k)for k in modesB]);lam=K+r;lam=np.r_[lam,lam]
    a=np.exp(-lam*h);c=np.sqrt(-np.expm1(-2*lam*h)/lam)/np.sqrt(2)
    J=np.zeros((30,N*6))
    for f in range(5):
        T=n0+f*ds
        for j in range(T):
            for i in range(6):
                k=3*f+i%3+15*(i//3);J[k,6*j+i]=c[i]*a[i]**(T-j-1)
    s=np.tile(nu/2,5);S=np.diag(np.r_[s,s]);return J.T@np.linalg.inv(J@J.T+S),n0,ds,N
def efourier(C,u):
    E=np.zeros((len(u),C.N),complex);ix=[C.model.idx[k]for k in modesB]
    E[:,ix]=(u[:,:3]+1j*u[:,3:])/np.sqrt(2);E[:,C.N-1-np.array(ix)]=E[:,ix].conj()
    return E
def jvp(C,path,loc,u,n0,ds):
    # u: independent Gaussian real coordinates on selected shell innovations
    # in the .064 prehistory and four frame intervals.
    n=u.shape[1];V=np.zeros((n,C.N),complex);inner=np.zeros(n);out=[];res=0.
    for j in range(len(u)):
        X=path[loc+j];Y=path[loc+j+1];e=efourier(C,u[j]);zz=C.innovation(X,Y);inner+=dot(zz,e)
        F=C.model.field(X);rhs=C.a*V+C.beta*C.dd(F,V)+C.c*e;V=C.solve_tan(Y,rhs)
        if j+1>=n0 and (j+1-n0)%ds==0:
            out.append(V[:,[C.model.idx[k]for k in modesB]].copy())
    assert len(out)==5
    return np.stack(out,axis=1),inner
def audit():
    # Tiny artificial path, no equilibrium draw, only unit FD for base JVP.
    r=1.3109702761792865;h=.004;C=KnownBaseCombined(3,r,h,-112.1878938557258);rng=np.random.default_rng(202612270993);n=2;N=5;n0=1;ds=1
    X=.05*realnoise(rng,n,C.N);A=[X.copy()];Z=[];u=.1*rng.normal(size=(N,n,6))
    for j in range(N):
        z=realnoise(rng,n,C.N);Z.append(z);X=C.solve(C.a*X+C.beta*C.D(X)+C.c*z,tol=1e-12);A.append(X)
    d,inn=jvp(C,np.array(A),0,u,n0,ds);eps=1e-5
    pred=[];ix=[C.model.idx[k]for k in modesB]
    for sign in [-1,1]:
        X=A[0].copy();a=[]
        for j in range(N):
            X=C.solve(C.a*X+C.beta*C.D(X)+C.c*(Z[j]+sign*eps*efourier(C,u[j])),tol=1e-12);a.append(X[:,ix])
        pred.append(np.stack(a,axis=1))
    err=float(np.max(abs(d-(pred[1]-pred[0])/(2*eps))));ierr=float(np.max(abs(inn-sum(dot(z,efourier(C,du))for z,du in zip(Z,u)))))
    assert err<1e-7 and ierr<1e-8
    out=dict(scope='artificial short arbitrary-start known-base innovation directional derivative; no physical experiment',max_JVP_FD_error=err,max_recovered_inner_error=ierr);Path('R3_fiber_B_replay_synthetic_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
def run(root):
    root=Path(root);wh,W,ridge,err=fit(root);rows=[];raw=[]
    for seed in [202612270966,202612270967]:
        levels=[]
        for lev in range(2):
            h=.004/(lev+1);C=KnownBaseCombined(3,1.3109702761792865,h,-112.1878938557258);y,eta,dv,starts,meta=get(root,seed,lev)
            N=round(52./h);p=np.memmap(root/str(seed)/f'base_{lev}.dat',dtype=np.complex128,mode='r',shape=(N+1,4,C.N));ref,n0,ds,Ns=reference(h,C.r)
            ids=np.arange(0,200,10);res=[]
            for i in ids:
                # Direction is only a function of Y via previously fit regression.
                pred=features(real(y[i]),wh)@W;u=(pred@ref.T).reshape(4,Ns,6).transpose(1,0,2)
                loc=round(T0/h)+int(starts[i])*(lev+1)-n0;actual,inner=jvp(C,p,loc,u,n0,ds)
                z=lscore(eta[i],dv[i],nu);control=inner-lscore(eta[i],actual,nu);f=witness(y[i],'B')
                res.append(np.stack([z,control,z+control,f*control],axis=0))
            levels.append(np.array(res));print('fiber replay',seed,lev,'completed',flush=True)
        raw.append(np.stack(levels))
    A=np.concatenate(raw,axis=-1);n=A.shape[-1];assert n==8
    # first 3 metrics squared; witness×control signed expectation is separate.
    p=np.concatenate([(A[:,:,:3]**2).mean(1),A[:,:,3:].mean(1)],axis=1);mean=p.mean(-1);se=p.std(-1,ddof=1)/np.sqrt(n)
    out=dict(scope='posthoc development, deterministic replay of existing paired root base, no additional physical samples; u(Y) trained separately, true nonlinear J replay, no strict step/stat',n=n,movies_per_chain=20,metrics=['raw_noise_score_squared','fiber_control_squared','corrected_score_squared','fixed_odd_witness_times_null'],level_mean=mean.tolist(),SE=se.tolist(),fine_reduction=float(mean[1,0]/mean[1,2]),train_prediction_MSE=err,ridge=ridge)
    Path('R3_fiber_B_replay_result.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed('R3_fiber_B_replay_receipt.npz',raw=A,wh=wh,W=W);print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--root');a=p.parse_args();run(a.root)if a.root else audit()
