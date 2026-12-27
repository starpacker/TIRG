"""Replay identical camera bridges with frozen improved physical Hodge potentials.
Numerical path quadrature only, no new fit and no physical score certificate."""
from posterior_quadratic_null import *
import posterior_quadratic_null as QN
from fast_hodge_score_values import Fast
FST=Fast()
def vals_hodge(X,J,step):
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
    U=np.concatenate([X[0],X[-1]]);hc,ell=FST.eval(U)
    hc=hc.reshape(2,n);ell=ell.reshape(2,n)
    D=hc[0]-hc[1]+dot((bc[1:]+bc[:-1])/2,X[1:]-X[:-1]).sum(0)
    E=hc[0]+hc[1]-np.trapezoid(d,dx=step,axis=0)
    S=ell[0]-ell[1]+D*E/2
    return np.exp(L)*S,np.exp(L)
def ej(Y,Mv):
    n=Y.shape[1];y=np.concatenate([Y[0],Y[-1]]);m=np.concatenate([Mv[0],Mv[-1]])
    v=np.concatenate([y+r*m for r in nodes]);hs=[];es=[]
    for a in np.array_split(v,(len(v)+63)//64):
        h,ell=FST.eval(a);hs.append(h);es.append(ell)
    hc=np.concatenate(hs).reshape(7,2,n);ell=np.concatenate(es).reshape(7,2,n)
    return np.einsum('kr,rsn->ksn',weights,hc),np.einsum('kr,rsn->ksn',weights,ell)
QN.endjets=ej
def run(seed=202612270649,ncam=4,nrep=24):
    rng=np.random.default_rng(seed);J=Jensen(2.974);t=time.time()
    C=(rng.normal(size=(8,3,5))+1j*rng.normal(size=(8,3,5)))/np.sqrt(2);C=np.einsum('kij,bkj->bki',J.L,C)
    old=np.load(here/'posterior_quadratic_null_202612270649.npz');assert np.array_equal(C,old['camera'])
    output=[]
    for i,camv in enumerate(C[:ncam]):
        cm=np.repeat(camv[None],nrep,axis=0);X=ou_path(rng,nrep,J,cm);m=conditional_mean(J,cm);z=X-m
        Y=z[::2];M0=m[::2];M1=m[::-2];step=2*dt;q=[]
        for mean,sign in [(M0,1),(M1,1),(M0,-1),(M1,-1)]:
            p,w=vals_hodge(mean+sign*Y,J,step);q.append(np.stack([p,w],axis=-1))
        Q=np.stack(q,axis=1);P=Q[:,:,0];joint=(P[:,0]-P[:,1]+P[:,2]-P[:,3])/4
        p0,p2,l,s=jets(Y,M0,J,step);p0b,p2b,lb,sb=jets(Y,M1,J,step)
        assert np.max(abs(p0-p0b))<1e-8
        quadratic=(p2-p2b)/2;R=joint-quadratic;den=Q[:,:,1].mean(1)
        output.append(np.c_[P[:,0],joint,quadratic,R,den])
        assert np.max(abs(den-old['rows'][i,:,4]))<1e-10
        print(i,'new SD',np.std(output[-1],axis=0),'old SD',old['rows'][i].std(0),'elapsed',time.time()-t,flush=True)
        np.savez_compressed(here/f'posterior_hodge_quadratic_replay_{seed}.npz',camera=C[:len(output)],rows=np.stack(output),old=old['rows'][:len(output)])
    A=np.stack(output);B=old['rows'][:ncam]
    result=dict(scope='same conditional Gaussian path replay, frozen improved exact quadrature polynomial score potentials; still trial and grid diagnostics',seed=seed,ncam=ncam,nrep=nrep,columns=['raw','joint','quadratic','high_remainder','weight'],new_SD=np.sqrt(A.var(1,ddof=1).mean(0)).tolist(),old_SD=np.sqrt(B.var(1,ddof=1).mean(0)).tolist(),paired_delta_RMS=np.sqrt(((A-B)**2).mean((0,1))).tolist(),old_conditional_means=(B[:,:,:4].mean(1)/B[:,:,4].mean(1)[:,None]).tolist(),new_conditional_means=(A[:,:,:4].mean(1)/A[:,:,4].mean(1)[:,None]).tolist(),elapsed=time.time()-t)
    (here/'posterior_hodge_quadratic_replay.json').write_text(json.dumps(result,indent=2)+'\n');print(result,flush=True)
if __name__=='__main__':run()
