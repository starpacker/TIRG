"""Conditional Gaussian posterior symmetry controls for the *physical* weak score surrogate.
Exact conditional projection identities; finite-grid/approximate-potential diagnostics only.
"""
import numpy as np,json,time
from pathlib import Path
from posterior_path_polynomial_screen import Jensen,ou_path,scoreJ,times,frames,dt,M,N,camera,noises,realnoise
from centered_weak_score_gauge import features,apply,c1,here
c=41.2
fit=np.array(json.loads((here/'centered_weak_score_gauge.json').read_text())['rows'][1]['ell_coeff'])
K=M.K;i0=M.i0
def dot(a,b):return np.sum((a.conj()*b).real,axis=-1)
def vals(X,J,step):
    # X shape time,samples,modes; time-symmetric discretization by construction.
    nt,n,_=X.shape
    A=X.reshape(-1,N);F,KF=M.field(np.stack([A,K*A]))
    b=M.modes(F*KF)-.5*K*M.modes(F*F)
    B=-(1+K)*A-M.modes(F**3)/6
    DB=-.5*M.modes(F*F);DB[:,i0]-=1
    bc=b+c*DB;d=dot(bc,B)-c*N*A[:,i0].real
    H=(J.m-1)*np.sum(abs(A)**2,axis=-1)/2-(F**4).mean(axis=(-3,-2,-1))/24
    C=(J.m-1)*A-M.modes(F**3)/6
    W=-(J.m-1)*N/2+N*np.sum(abs(A)**2,axis=-1)/4+dot(J.q*A,C)/2-dot(C,C)/4
    H=H.reshape(nt,n);W=W.reshape(nt,n);bc=bc.reshape(nt,n,N);d=d.reshape(nt,n)
    L=(H[0]+H[-1])/2+np.trapezoid(W,dx=step,axis=0)
    U=np.concatenate([X[0],X[-1]]);_,B0,odd,even=features(U)
    h,_,_=apply(odd,c1);ell,_,_=apply(even,fit)
    hc=(h+c*B0[:,i0].real).reshape(2,n);ell=ell.reshape(2,n)
    D=hc[0]-hc[1]+dot((bc[1:]+bc[:-1])/2,X[1:]-X[:-1]).sum(0)
    E=hc[0]+hc[1]-np.trapezoid(d,dx=step,axis=0)
    S=ell[0]-ell[1]+D*E/2
    return np.exp(L)*S,np.exp(L)
def conditional_mean(J,camera_movie):
    m=np.zeros((len(times),len(camera_movie),N),complex)
    for k,i in enumerate(camera):
        cr=np.exp(-J.q[i]*np.abs(times[:,None]-frames[None,:]))/J.q[i]
        m[:,:,i]=(cr@J.Sin[k]@camera_movie[:,k,:].T)
        m[:,:,N-1-i]=m[:,:,i].conj()
    return m
def run(seed=202612270648,ncam=8,nrep=32):
    rng=np.random.default_rng(seed);J=Jensen(2.974);t=time.time()
    C=(rng.normal(size=(ncam,3,5))+1j*rng.normal(size=(ncam,3,5)))/np.sqrt(2);C=np.einsum('kij,bkj->bki',J.L,C)
    rows=[];audit=[]
    for i,camera_movie in enumerate(C):
        cam=np.repeat(camera_movie[None],nrep,axis=0)
        X=ou_path(rng,nrep,J,cam);m=conditional_mean(J,cam);z=X-m
        # Reversal and sign of latent residual preserve conditional Gaussian law.
        # P(M+Rz)=-P(RM+z) for time-odd weighted score; compute both
        # by using same residual in two means to avoid cancellation errors.
        q=[]
        for j,(mean,sign)in enumerate([(m,1),(m[::-1],1),(m,-1),(m[::-1],-1)]):
            y=mean+sign*z
            # fine .001 by subgrid of .0005 original draws; coarse .002 paired.
            p,w=vals(y[::2],J,2*dt);pc,wc=vals(y[::4],J,4*dt)
            q.append(np.stack([p,w,pc,wc],axis=-1))
        Q=np.stack(q,axis=1)
        comb=lambda j:np.stack([Q[:,0,j],(Q[:,0,j]-Q[:,1,j])/2,(Q[:,0,j]+Q[:,2,j])/2,(Q[:,0,j]-Q[:,1,j]+Q[:,2,j]-Q[:,3,j])/4],axis=1)
        U=comb(0);V=comb(2);W=Q[:,:,1].mean(axis=1);Wc=Q[:,:,3].mean(axis=1)
        rows.append(np.c_[U,V,W,Wc])
        print(i,'rms',np.sqrt((U*U).mean(0)),'sd',U.std(0),'weighted score',U.mean(0)/W.mean(),'seconds',time.time()-t,flush=True)
        if i==0:
            p,w=vals(X[::2],J,2*dt);pr,wr=vals(X[::-2],J,2*dt);ps,ws=vals(-X[::2],J,2*dt)
            audit=[np.max(abs(p+pr)),np.max(abs(p-ps)),np.max(abs(w-wr)),np.max(abs(w-ws))]
    A=np.stack(rows);U=A[:,:,:4];V=A[:,:,4:8];names=['raw','time_reversal','latent_inversion','joint']
    out=[]
    for j,k in enumerate(names):
        un=U[:,:,j];vn=V[:,:,j];var=np.mean(np.var(un,axis=1,ddof=1));base=np.mean(np.var(U[:,:,0],axis=1,ddof=1))
        out.append(dict(method=k,pooled_conditional_SD=float(var**.5),variance_gain=float(base/var),conditional_estimates=(un.mean(1)/A[:,:,8].mean(1)).tolist(),paired_grid_delta_RMS=float(np.mean((un-vn)**2)**.5)))
    result=dict(scope='exact conditional symmetry identities; Gaussian reference bridge and true passive path weight evaluated by numerical trapezoid, approximate old h/ell; NOT a certificate or active trajectory',seed=seed,ncam=ncam,nrep=nrep,ref_mass=J.m,steps=[.002,.001],audit=list(map(float,audit)),results=out,elapsed=time.time()-t)
    (here/'posterior_conditional_symmetry_m2974.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(here/f'posterior_conditional_symmetry_m2974_{seed}.npz',rows=A,camera=C)
    print(result,flush=True)
if __name__=='__main__':run()
