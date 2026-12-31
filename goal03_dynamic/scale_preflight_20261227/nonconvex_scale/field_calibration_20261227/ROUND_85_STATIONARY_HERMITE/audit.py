"""R85 fixed Gaussian-scale Hermite generator tests on existing unordered static archives.
Each chain is one replicate. No physical integration or chronology recovery.
CV beta=1, additional cross-fit coefficient using the opposite independent root.
"""
from pathlib import Path
import math,hashlib,json,sys
import numpy as np
from numpy.polynomial.hermite_e import herme2poly
wd=Path(__file__).resolve().parent.parent
p=wd/'tirg_r83_nongaussian/audit.py';code=p.read_text()
ns={'__file__':str(p)}
exec(code[:code.index('\nrows=[]')],ns)
old=ns['old'];new=ns['new'];moments=ns['moments'];exact=ns['exact'];a=ns['a']
def residual(M,R,r,H):
    # M shape [chains,4,7] or [4,7]. B raw moments degree 0:3.
    Q,A,C,G=np.moveaxis(M,-2,0)
    F=H/R**2.5;tau=r/R**2
    B=F*Q[...,0:4]-tau*Q[...,1:5]-Q[...,3:7]/18-A[...,1:5]/6-C[...,0:4]/18+a*G[...,0:4]
    s0=1/np.sqrt(R*old['m0']); V=R**3
    E=[]
    for k in range(4):
        coeff=herme2poly(np.eye(4)[k])/s0**np.arange(k+1)
        term=V*s0*(B[...,:len(coeff)]@coeff)
        if k:
            d=herme2poly(np.eye(4)[k-1])/s0**np.arange(k)
            term+=k*(Q[...,:len(d)]@d)
        E.append(term)
    return np.stack(E,axis=-1)
def stats(X):
    se=X.std(axis=0,ddof=1)/np.sqrt(len(X))
    mean=X.mean(0)
    return {'mean':mean.tolist(),'se_descriptive':se.tolist(),
            'mean_over_se':(mean/np.where(se>0,se,np.nan)).tolist(),
            'root_means':[X[i:i+4].mean(0).tolist() for i in (0,4)],
            'positive_counts':(X>0).sum(0).tolist(),'chain_values':X.tolist()}
def cv_fit(Y,Z,E):
    out=[];betas=[]
    for i in (0,4):
        j=4-i; y=Y[j:j+4];z=Z[j:j+4]
        yc=y-y.mean(0);zc=z-z.mean(0);var=(zc*zc).sum(0)
        beta=np.clip((yc*zc).sum(0)/np.where(var>0,var,1),0,2)
        out.append(Y[i:i+4]-beta*(Z[i:i+4]-E));betas.append(beta.tolist())
    return np.concatenate(out),betas
rows=[]
for R in [3,4,5,8]:
    keys=np.array([(i,j,k) for i in range(-R,R+1) for j in range(-R,R+1) for k in range(-R,R+1) if i*i+j*j+k*k<=R*R]);k2=np.sum(keys*keys,axis=1)
    data=[];refs=[]
    for seed in (old['seeds'][R] if R<8 else new['seeds'][R]):
        if R<8:
            f=wd/'tirg_r75_calibrated_static_raw'/f'R{R}_static_drift_20261227{seed}_snapshots.npz';sha=old['hashes'][seed];ref=old['gaussian_ref'](202612270000+seed,9*k2)
        else:
            f=wd/'tirg_r8_static_20261231/replacement_raw'/f'R8_{seed}_unordered_static.npz';sha=json.loads((f.parent/f'R8_{seed}_RECEIPT.json').read_text())['sha256'];ref=new['gaussian_ref'](seed,9*k2)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        refs.append(moments(ref,R,keys,k2));del ref
        x=np.load(f)['snapshots'];data.append([moments(x[j],R,keys,k2) for j in (0,1)]);del x
    params=(old if R<8 else new)['params'][R];Z=residual(np.concatenate(refs),R,*params);E=residual(exact(R,k2),R,*params)
    raw=[];controlled=[];cross=[]
    for j in (0,1):
        Y=residual(np.concatenate([x[j] for x in data]),R,*params)
        C=Y-Z+E;X,beta=cv_fit(Y,Z,E)
        raw.append(Y);controlled.append(C);cross.append(X)
        rows.append({'R':R,'level':['coarse','fine'][j],'reference_mean_exact':E.tolist(),'reference_chain_values':Z.tolist(),'raw':stats(Y),'cv':stats(C),'crossfit_cv':stats(X),'heldout_betas':beta,
                   'raw_cv_variance_ratio':(Y.var(0,ddof=1)/C.var(0,ddof=1)).tolist()})
    rows[-1]['fine_minus_coarse']=stats(controlled[1]-controlled[0])
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'fixed Hermite tests of actual generator in stationary distribution; chains are independent roots/innovations, finite-burn stationary inference unverified; descriptive uncertainty only','rows':rows},indent=2))
