"""Exact known quartic Gaussian weak-g conditional control, applied to actual passive trial.
Formal Gaussian reference only; actual path weights and old frozen potential finite grid diagnostic."""
from posterior_conditional_symmetry_m2974 import *
from quartic_camera_stationarity_basis import canon,S
from fast_hodge_score_values import Fast
from math import factorial
from collections import Counter
from itertools import combinations,combinations_with_replacement,product
FST=Fast(2.974,0.)
# Frozen scale factor for unnormalized physical likelihood; arbitrary control coefficient, NOT estimated Z.
Z0=np.exp(1.886)
def ref_score(X,J,step):
    nt,n,_=X.shape;A=X.reshape(-1,N)
    F,KF=M.field(np.stack([A,K*A]));b=M.modes(F*KF)-.5*K*M.modes(F*F)
    b[:,i0]-=c*J.m;d=dot(b,-J.q*A)
    bc=b.reshape(nt,n,N);d=d.reshape(nt,n)
    U=np.concatenate([X[0],X[-1]])
    h0,dh0=FST.S.h0(U);hc=(h0-c*J.m*U[:,i0].real).reshape(2,n)
    ell=(FST.ell0(U)+c*dh0[:,i0].real).reshape(2,n)
    D=hc[0]-hc[1]+dot((bc[1:]+bc[:-1])/2,X[1:]-X[:-1]).sum(0)
    E=hc[0]+hc[1]-np.trapezoid(d,dx=step,axis=0)
    return ell[0]-ell[1]+D*E/2
def known_polynomial(C,J,A):
    # C shape n,3,5 positive modes. Proper complex covariance inverse as before.
    vis=[tuple(M.keys[i])for i in camera];modes=sorted(vis+[tuple(-x for x in k)for k in vis])
    data={};inv={}
    for j,k in enumerate(vis):
        neg=tuple(-x for x in k);z=C[:,j,:]@J.Sin[j]
        data[k]=z;data[neg]=z.conj();inv[k]=inv[neg]=J.Sin[j]
    total=np.zeros(len(C),complex)
    here=Path(__file__).resolve().parent
    O=[tuple((tuple(k),t)for k,t in o)for o in json.loads((here/'quartic_camera_stationarity_basis.json').read_text())['orbits']]
    ix={k:i for i,k in enumerate(O)}
    splits=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
    for W in combinations_with_replacement(modes,4):
        if any(sum(k[j]for k in W)for j in range(3)):continue
        m=__import__('math').prod(factorial(v)for v in Counter(W).values())
        for t in product(range(5),repeat=4):
            k,s=canon(W,t)
            if not s:continue
            co=s*A[ix[k]]/m
            if abs(co)<1e-16:continue
            z=[data[k][:,j]for k,j in zip(W,t)]
            def cov(i,j):return inv[W[i]][t[i],t[j]] if tuple(-a for a in W[i])==W[j]else 0.
            p=z[0]*z[1]*z[2]*z[3]
            for i,j in combinations(range(4),2):
                rem=[k for k in range(4)if k!=i and k!=j];p=p-cov(i,j)*z[rem[0]]*z[rem[1]]
            p=p+sum(cov(*i)*cov(*j)for i,j in splits)
            total+=co*p
    assert np.max(abs(total.imag))<1e-10
    return total.real
def run(seed=202612270648,ncam=8,nrep=32):
    rng=np.random.default_rng(seed);J=Jensen(2.974);t=time.time();here=Path(__file__).resolve().parent
    C=(rng.normal(size=(ncam,3,5))+1j*rng.normal(size=(ncam,3,5)))/np.sqrt(2);C=np.einsum('kij,bkj->bki',J.L,C)
    old=np.load(here/'posterior_conditional_symmetry_m2974_202612270648.npz');assert np.array_equal(C,old['camera'])
    A=np.array([x['weak_g_signed']for x in json.loads((here/'quartic_gaussian_weak_response.json').read_text())['rows']])
    known=known_polynomial(C,J,A)
    arng=np.random.default_rng(202612270652);G=(arng.normal(size=(4096,3,5))+1j*arng.normal(size=(4096,3,5)))/np.sqrt(2);G=np.einsum('kij,bkj->bki',J.L,G)
    refcheck=known_polynomial(G,J,A);print('known score norm sample',np.mean(refcheck**2),'analytic',json.loads((here/'quartic_gaussian_weak_response.json').read_text())['norm2'],flush=True)
    output=[]
    for i,camv in enumerate(C):
        cm=np.repeat(camv[None],nrep,axis=0);X=ou_path(rng,nrep,J,cm);m=conditional_mean(J,cm);z=X-m
        q=[]
        for mean,sign in [(m,1),(m[::-1],1),(m,-1),(m[::-1],-1)]:
            y=mean+sign*z;p=ref_score(y[::2],J,2*dt);pc=ref_score(y[::4],J,4*dt)
            q.append(np.stack([p,pc],axis=-1))
        Q=np.stack(q,axis=1);ref=(Q[:,0,0]-Q[:,1,0]+Q[:,2,0]-Q[:,3,0])/4
        refc=(Q[:,0,1]-Q[:,1,1]+Q[:,2,1]-Q[:,3,1])/4
        P=old['rows'][i,:,3];Pc=old['rows'][i,:,7];res=P-Z0*(ref-known[i]);resc=Pc-Z0*(refc-known[i])
        output.append(np.c_[P,ref,res,Pc,refc,resc,old['rows'][i,:,8]])
        print(i,'P/Ref/res SD',np.std(output[-1],axis=0),'known',known[i],'MC ref',ref.mean(),'elapsed',time.time()-t,flush=True)
    V=np.stack(output);var=V.var(1,ddof=1).mean(0)
    out=dict(scope='formal Gaussian reference quartic score as known conditional control; actual old trial path weight and time-grid finite, no physical KL',seed=seed,ncam=ncam,nrep=nrep,Z0=Z0,known_score_reference_MC_norm2=float(np.mean(refcheck**2)),analytic_ref_norm2=float(json.loads((here/'quartic_gaussian_weak_response.json').read_text())['norm2']),known_ref_values=known.tolist(),reference_conditional_MC=V[:,:,1].mean(1).tolist(),pooled_SD=np.sqrt(var).tolist(),variance_gain=float(var[0]/var[2]),paired_grid_RMS_uncontrolled=float(np.mean((V[:,:,0]-V[:,:,3])**2)**.5),paired_grid_RMS_controlled=float(np.mean((V[:,:,2]-V[:,:,5])**2)**.5),elapsed=time.time()-t)
    (here/'conditional_gaussian_score_control.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'conditional_gaussian_score_control_{seed}.npz',camera=C,rows=V,known=known)
    print(out,flush=True)
if __name__=='__main__':run()
