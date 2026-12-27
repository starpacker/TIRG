"""Held-root stationary tensor control of the complete finite-gap trial skew.
Only prior unordered static data. Fixed original .004 gap; no physical simulations.
"""
from static_finite_gap_shell_krylov import *
def sample(M,X,B,cam):
    d,g,cuts=eval_shell_gap(M,X,B,cam,return_samples=True);n=d.shape[-1]//2
    f=d[...,:n];Lf=d[...,n:]
    # Each tensor product has exactly zero generator mean in true stationary state.
    a=f[:,:3,:,None]*Lf[:,3,None,None,:]
    b=Lf[:,:3,:,None]*f[:,3,None,None,:]
    gamma=2*np.einsum('nijk,nlk->nijl',g[:,:3],g[:,3])
    Sij=a-b;Zij=a+b+gamma
    q=evaluate2(M,X,B,cam)
    cv=q[:,[2,4,5],2];Lr=q[:,[2,4,5],5]
    return Sij,Zij,cv,Lr
def weights(mat,t):
    q,w=leggauss(48);s=t*(q+1)/2;w=w*t/2
    out=[]
    for cam in range(2):
        C=np.array([[expm(z*m)[:,0]for m in mat[cam,0]]for z in s])
        out.append(np.einsum('s,sij,sk->ijk',w,C[::-1,:3,:],C[:,3,:]))
    return np.array(out)
def make(data,W,t):
    # data arrays chain,camera,sample,pair,dim,dim
    S,Z,cv,Lr=data
    raw=np.einsum('acspij,cpij->acsp',S,W)
    base=raw-t*cv
    feats=np.concatenate([Z.reshape(*Z.shape[:4],-1),Lr[...,None]],axis=-1)
    return raw,base,feats
def fit_control(base,feats):
    d=feats.shape[-1];out=np.zeros((2,3,d))
    for i in range(2):
      for k in range(3):
        X=feats[:,i,:,k].reshape(-1,d);y=base[:,i,:,k].reshape(-1)
        X=X-X.mean(0);yc=y-y.mean();s=np.maximum(np.sqrt(np.mean(X*X,axis=0)),1e-20);Z=X/s
        # Freeze same numerical ridge across all pairs; no time-arrow samples acquired or used.
        out[i,k]=np.linalg.solve(Z.T@Z+1e-3*len(Z)*np.eye(d),Z.T@yc)/s
    return out
def audit(data,W,beta,t,bounds):
    raw,base,Z=make(data,W,t);v=base-np.einsum('acspd,cpd->acsp',Z,beta)
    V=np.stack([raw,base,v],axis=-1);chain=V.mean(2);mean=chain.mean(0);se=chain.std(0,ddof=1)/2
    var=V.var(2,ddof=1).mean(0);bound=np.array(bounds)
    return dict(mean=mean.tolist(),chain_SE=se.tolist(),var=var.tolist(),product_error_nominal=bound.tolist(),
                nominal_separate=(abs(mean[...,2])>bound).tolist(),chain_means=chain.tolist())
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;rates=[tuple(float(M.K[M.idx[p]]+M.m[0])for p in ps)for ps in CAM.values()]
    p=HERE/f'R{R}_static_finite_gap_shell_moments.npz';z=np.load(p);C,E=z['C'],z['E']
    shell=json.loads((HERE/f'R{R}_static_finite_gap_shell_krylov.json').read_text())['roots']
    roots=[];pins=[]
    for root,seed in enumerate(SEEDS[R]):
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots'];lev=[]
        for l in range(2):
            chains=[]
            for c in range(N):
                X=snap[l,:,c,:];o=[]
                for j in range(0,len(X),10):
                    Y=X[j:j+10];B=drift(M,Y);o.append([sample(M,Y,B,cam)for cam in CAM])
                # each result (camera,sample,pair,...).
                chains.append([np.concatenate([np.stack([q[i]for q in batch]) for batch in o],axis=1) for i in range(4)])
            lev.append([np.stack([c[i]for c in chains])for i in range(4)])
        roots.append(lev)
    out=[];t=.004
    for held in range(2):
        mat=fit(C[1-held,1].mean(0),E[1-held,1].mean(0),rates);W=weights(mat,t)
        # fit only to other root; actual full time trial weights freeze before held data is used.
        _,base,feats=make(roots[1-held][1],W,t);beta=fit_control(base,feats)
        lev=[]
        for l in range(2):
            bounds=[[q['product_error_nominal']for q in c]for c in shell[held]['coarse_fine'][l][0][str(t)]]
            lev.append(audit(roots[held][l],W,beta,t,bounds))
        out.append(dict(held=held,beta=beta.tolist(),coarse_fine=lev))
        f=lev[1];print(R,held,'B mean raw/first/controlled',np.round(np.array(f['mean'])[1],6).tolist(),'SE',np.round(np.array(f['chain_SE'])[1],6).tolist(),'nominal',f['nominal_separate'][1],flush=True)
    (HERE/f'R{R}_static_finite_gap_bilinear_control.json').write_text(json.dumps(dict(R=R,scope='full finite-gap trial static tensor control, independent-root training, old unordered approved static data only, no strict moment certificate',raw_sha256=pins,roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
