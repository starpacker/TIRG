"""Samplewise quadratic subtraction of the actual numerator: analytic directional jets.
Reference Gaussian latent residual independent of camera; all quadratic functions annihilated
by the true numerator's fourth-chaos selection. Diagnostic surrogate h/ell only."""
from posterior_conditional_symmetry import *
from itertools import product
# endpoint hbar polynomial degree <=5, ellbar <=6. Exact 7-node coefficient extraction.
nodes=np.arange(-3.,4.)
mat=np.array([nodes**k for k in range(7)])
weights=np.linalg.solve(mat,np.eye(7)[:,:3]).T
def conv(a,b):
    return np.stack([sum(a[j]*b[k-j]for j in range(k+1))for k in range(3)],axis=0)
def fdot(a,b):
    return np.stack([sum(dot(a[j],b[k-j])for j in range(k+1))for k in range(3)],axis=0)
def endjets(Y,Mv):
    n=Y.shape[1]
    y=np.concatenate([Y[0],Y[-1]]);m=np.concatenate([Mv[0],Mv[-1]])
    v=np.concatenate([y+r*m for r in nodes])
    # chunk to avoid large feature tensor
    hs=[];es=[]
    for a in np.array_split(v,(len(v)+63)//64):
        _,B,odd,even=features(a);h,_,_=apply(odd,c1);ell,_,_=apply(even,fit)
        hs.append(h+c*B[:,i0].real);es.append(ell)
    hc=np.concatenate(hs).reshape(7,2,n);ell=np.concatenate(es).reshape(7,2,n)
    return np.einsum('kr,rsn->ksn',weights,hc),np.einsum('kr,rsn->ksn',weights,ell)
def jets(Y,Mv,J,step):
    # Y and Mv path arrays, coefficients of r^j with no factorial.
    nt,n,_=Y.shape;A=Y.reshape(-1,N);V=Mv.reshape(-1,N);Z=np.zeros_like(A)
    X=np.stack([A,V,Z]);F0,F1,KF0,KF1=M.field(np.stack([A,V,K*A,K*V]))
    FF=np.stack([F0*F0,2*F0*F1,F1*F1])
    FFF=np.stack([F0**3,3*F0*F0*F1,3*F0*F1*F1])
    FFFF=np.stack([F0**4,4*F0**3*F1,6*F0*F0*F1*F1])
    B=-(1+K)*X-M.modes(FFF)/6
    b=M.modes(np.stack([F0*KF0,F1*KF0+F0*KF1,F1*KF1]))-.5*K*M.modes(FF)
    DB=-.5*M.modes(FF);DB[0,:,i0]-=1
    bc=b+c*DB;d=fdot(bc,B)-c*N*X[:,:,i0].real
    s=fdot(X,X);H=(J.m-1)*s/2-FFFF.mean(axis=(-3,-2,-1))/24
    C=B+J.q*X;W=N*s/4+fdot(J.q*X,C)/2-fdot(C,C)/4;W[0]-=(J.m-1)*N/2
    H=H.reshape(3,nt,n);W=W.reshape(3,nt,n);bc=bc.reshape(3,nt,n,N);d=d.reshape(3,nt,n)
    logw=(H[:,0]+H[:,-1])/2+np.trapezoid(W,dx=step,axis=1)
    dx=np.diff(X.reshape(3,nt,n,N),axis=1);integ=fdot((bc[:,1:]+bc[:,:-1])/2,dx).sum(1)
    h,ell=endjets(Y,Mv)
    D=h[:,0]-h[:,1]+integ;E=h[:,0]+h[:,1]-np.trapezoid(d,dx=step,axis=1)
    S=ell[:,0]-ell[:,1]+conv(D,E)/2
    # exact r² coefficient of exp(J) S, not finite difference.
    P2=np.exp(logw[0])*(S[2]+logw[1]*S[1]+(logw[2]+logw[1]**2/2)*S[0])
    P0=np.exp(logw[0])*S[0]
    return P0,P2,logw,S
def run(seed=202612270649,ncam=8,nrep=24):
    rng=np.random.default_rng(seed);J=Jensen(2.974);t=time.time()
    C=(rng.normal(size=(ncam,3,5))+1j*rng.normal(size=(ncam,3,5)))/np.sqrt(2);C=np.einsum('kij,bkj->bki',J.L,C)
    output=[];audit=[]
    for i,camv in enumerate(C):
        cm=np.repeat(camv[None],nrep,axis=0);X=ou_path(rng,nrep,J,cm);m=conditional_mean(J,cm);z=X-m
        Y=z[::2];M0=m[::2];M1=m[::-2];step=2*dt
        q=[]
        for mean,sign in [(M0,1),(M1,1),(M0,-1),(M1,-1)]:
            p,w=vals(mean+sign*Y,J,step);q.append(np.stack([p,w],axis=-1))
        Q=np.stack(q,axis=1);P=Q[:,:,0];joint=(P[:,0]-P[:,1]+P[:,2]-P[:,3])/4
        p0,p2,l,s=jets(Y,M0,J,step);p0b,p2b,lb,sb=jets(Y,M1,J,step)
        quadratic=(p2-p2b)/2;R=joint-quadratic
        if i==0:
            assert np.max(abs(p0-p0b))<1e-8
            for eps in [.05,.025,.0125]:
                a,_=vals(Y+eps*M0,J,step);b,_=vals(Y-eps*M0,J,step)
                ap,_=vals(Y+eps*M1,J,step);bp,_=vals(Y-eps*M1,J,step)
                est=(a+b-ap-bp)/(4*eps*eps)
                audit.append(dict(eps=eps,max_abs=float(np.max(abs(est-quadratic))),RMS=float(np.mean((est-quadratic)**2)**.5)))
            direct,_=vals(Y,J,step)
            audit.append(dict(zero_score_replay=float(np.max(abs(direct-p0)))))
        den=Q[:,:,1].mean(1)
        output.append(np.c_[P[:,0],joint,quadratic,R,den])
        print(i,'sd',np.std(output[-1],axis=0),'conditional mean',np.mean(output[-1],axis=0),'elapsed',time.time()-t,flush=True)
    A=np.stack(output);var=A[:,:,:4].var(1,ddof=1).mean(0);rms=np.sqrt(np.mean(A[:,:,:4]**2,axis=(0,1)))
    result=dict(scope='quadratic samplewise camera polynomial subtraction, exact for true fourth-chaos projection; old approximate potential finite bridge diagnostic, conditional means not physical',seed=seed,ncam=ncam,nrep=nrep,mass=J.m,dt=2*dt,columns=['raw','joint','quadratic','high_remainder','weight'],conditional_SD=np.sqrt(var).tolist(),conditional_RMS=rms.tolist(),variance_gain_vs_joint=float(var[1]/var[3]),variance_gain_vs_raw=float(var[0]/var[3]),mean_weighted=(A[:,:,:4].mean(1)/A[:,:,4].mean(1)[:,None]).tolist(),audit=audit,elapsed=time.time()-t)
    (here/'posterior_quadratic_null.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(here/f'posterior_quadratic_null_{seed}.npz',camera=C,rows=A)
    print(result,flush=True)
if __name__=='__main__':run()
