"""Independent-root finite-gap two-dimensional generator Krylov trial; no new acquisition."""
from static_finite_gap_primal_dual import *
from scipy.linalg import expm

def gather(M,Q):
    res=[]
    for l in range(2):
        vv=[];gg=[]
        for c in range(N):
            X=Q[l,:,c,:];o=[]
            for j in range(0,len(X),8):
                Y=X[j:j+8];B=drift(M,Y);o.append([evaluate_gap(M,Y,B,cam)for cam in CAM])
            vv.append(np.concatenate([np.stack([a[0]for a in q])for q in o],axis=1))
            gg.append(np.concatenate([np.stack([a[1]for a in q])for q in o],axis=1))
        res.append((np.concatenate(vv,axis=1),np.concatenate(gg,axis=1)))
    return res
def fit(data,rates):
    out=[]
    for cam in range(2):
        p=data[cam];a=2*np.array(rates[cam]);a=np.r_[a,np.dot(abs(CLOSURE[list(CAM)[cam]]),rates[cam])]
        mats=[]
        for f in range(4):
            X=np.c_[p[:,f,:2],np.ones(len(p))];Y=p[:,f,2]
            s=np.maximum(np.sqrt(np.mean(X*X,axis=0)),1e-20);Z=X/s
            B=np.linalg.solve(Z.T@Z+1e-6*len(Z)*np.eye(3),Z.T@Y)/s
            L=np.zeros((3,3));L[:,0]=[-a[f],1,0];L[:,1]=B;mats.append(L)
        out.append(mats)
    return np.array(out)
def audit_k(data,grad,rates,mats,Jctrl,t):
    out=[];q,w=leggauss(32);s=t*(q+1)/2;w=w*t/2
    for cam in range(2):
        d=data[cam];en=grad[cam].mean(0);a=2*np.array(rates[cam]);a=np.r_[a,np.dot(abs(CLOSURE[list(CAM)[cam]]),rates[cam])]
        d=np.concatenate([d[:,:,:2],np.ones((*d.shape[:2],1)),d[:,:,2:]],axis=2)
        cov=np.einsum('nfi,ngj->fgij',d,d)/len(d);M=np.einsum('nfi,nfj->fij',d,d)/len(d)
        C=np.array([[expm(t0*mat)[:,0]for mat in mats[cam]]for t0 in s])
        CT=np.array([expm(t*mat)[:,0]for mat in mats[cam]])
        Cd=np.einsum('fij,tfj->tfi',mats[cam],C)
        # true L u in f,r,1,Lr representation
        Lu=np.stack([-C[:,:,0]*a[None,:],C[:,:,0],np.zeros_like(C[:,:,0]),C[:,:,1]],axis=2)
        PD=np.concatenate([Cd,np.zeros_like(Cd[:,:,:1])],axis=2)
        Ru=PD-Lu;Rv=PD+Lu
        Ru2=np.maximum(0,np.einsum('tfi,fij,tfj->tf',Ru,M,Ru))
        Rv2=np.maximum(0,np.einsum('tfi,fij,tfj->tf',Rv,M,Rv))
        E=np.maximum(0,C[:,:,0]**2*en[:,0]+2*C[:,:,0]*C[:,:,1]*en[:,1]+C[:,:,1]**2*en[:,2])
        cases=[]
        for i in range(3):
            j=3;cv=cov[i,j]
            rawJ=(a[i]-a[j])*cv[0,0]+cv[0,1]-cv[1,0]
            # dual corrected bilinear difference, exact if residual product is zero.
            first=cv[0,:3]@CT[j]-CT[i]@cv[:3,0]
            d1=np.einsum('ti,ij,tj->t',C[::-1,i,:],cv[:3,:],Ru[:,j,:])
            d2=np.einsum('ti,ij,tj->t',Ru[:,i,:],cv[:,:3],C[::-1,j,:])
            trial=first-np.dot(w,d1-d2)+t*(Jctrl[cam,i]-rawJ)
            alternatives=[]
            for m in (.25,.5,1.,2.,4.):
                lam=m/t;dv=np.sqrt(np.einsum('t,tf->f',w*np.exp(-2*lam*s),(np.sqrt(Rv2/lam)+2*np.sqrt(E))**2))
                fu=np.sqrt(np.einsum('t,tf->f',w*np.exp(2*lam*(t-s)),Ru2/lam))
                alternatives.append((m,float(dv[i]*fu[j]+dv[j]*fu[i])))
            best=min(x[1]for x in alternatives)
            cases.append(dict(trial=float(trial),product_error_nominal=best,candidate_errors=alternatives,nominal_sign_certified=bool(abs(trial)>best),forward_residual_rms=(np.sqrt(np.einsum('t,tf->f',w,Ru2)/t)).tolist()))
        out.append(cases)
    return out
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;prior=json.loads(gzip.decompress((HERE/f'R{R}_static_neutral_skew_second_control.json.gz').read_bytes()))['results'];rates=[tuple(float(M.K[M.idx[p]]+M.m[0])for p in ps)for ps in CAM.values()];roots=[];pins=[]
    for root,seed in enumerate(SEEDS[R]):
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);roots.append(gather(M,np.load(p)['snapshots']))
    out=[]
    for held in range(2):
        mat=fit(roots[1-held][1][0],rates);lev=[]
        for l in range(2):
            d,e=roots[held][l];f=prior[1-held]['coarse_fine'][l];J=(np.array(f['mean'])*np.array(f['normalization'])[...,None])[:,[2,4,5],1]
            lev.append({str(t):audit_k(d,e,rates,mat,J,t)for t in (.004,.001,.00025)})
        out.append(dict(held_root=held,matrix=mat.tolist(),coarse_fine=lev));print(R,held,'B fixed lag trial/err',[(x['trial'],x['product_error_nominal'])for x in lev[1]['0.004'][1]],flush=True)
    (HERE/f'R{R}_static_finite_gap_krylov.json').write_text(json.dumps(dict(R=R,scope='independent-root static finite-step plug-in, raw full generator Krylov trial, no new acquisition or arrow data',raw_sha256=pins,roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
