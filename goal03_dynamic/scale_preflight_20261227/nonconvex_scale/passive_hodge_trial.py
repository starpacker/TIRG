"""Exact algebraic passive-Gibbs skew-divergence feature fit, physical R3.
No active trajectories, no certified moments."""
from physical_weak_score_galerkin import *
from pathlib import Path
from scipy.linalg import eigh
r=json.loads((here/'physical_weak_score_galerkin_v2.json').read_text());old_h=np.array(r['h_coeff'])
masses=[1.,2.,4.,8.,2.974]
def dot(a,b):return np.sum((a.conj()*b).real,axis=-1)
class Skew:
    def __init__(self,m):
        self.m=m;Q=K+m
        self.terms=[]
        for i,(j,k) in enumerate(triad):
            Bi=(K[j]+K[k]-K[i])/2;Bj=(K[i]+K[k]-K[j])/2
            f=-2*(Bi-Bj)/(Q[i]+Q[j]+Q[k])
            self.terms.append((j,k,f))
        self.div=np.zeros(N,complex);self.div[i0]=self.terms[i0][2].sum()
    def act(self,X,V):
        # V shape b,n or b,nf,n
        if V.ndim==2:V=V[:,None,:];squeeze=True
        else:squeeze=False
        out=np.zeros_like(V)
        for i,(j,k,f) in enumerate(self.terms):
            out[:,:,N-1-i]=np.sum(V[:,:,j]*(X[:,None,k]*f),axis=-1)
        return out[:,0]if squeeze else out
SK=[Skew(m)for m in masses]
def make(X,mode='full'):
    b,B,odd,even=features(X);a,A,L=odd;z=X[:,i0].real
    # low-degree even multiplier P: uniform², shell energies, total nonzero energy and uniform^4
    ps=[np.ones(len(X)),z*z,z**4];gs=[np.zeros_like(X),np.zeros_like(X),np.zeros_like(X)];gs[1][:,i0]=2*z;gs[2][:,i0]=4*z**3
    for k in [9,18,27,36,45,54,72,81]: # actual shells present only
        mask=K==k
        if mask.any():ps.append(np.sum(abs(X[:,mask])**2,axis=1));gs.append(2*X*mask)
    ps=np.array(ps).T;gs=np.stack(gs,axis=1)
    Fs=[];gauss_audit=[]
    for sk in SK:
        divmu=sk.act(X,B)+sk.div
        # δμ(PF)=P δμF+F ∇P (row divergence)
        F=ps[:,:,None]*divmu[:,None,:]+sk.act(X,gs)
        Fs.append(F)
        # verify skew property and Gaussian equality via corresponding OU h cubic and linear.
        divgamma=sk.act(X,-(K+sk.m)*X)+sk.div
        # Gauss audit using cubic h feature added for first four masses; fifth reconstruct separately.
        G=b-divgamma
        gauss_audit.append(G)
    return b,B,odd,np.concatenate(Fs,axis=1),np.array(gauss_audit),ps.shape[1]
def collect(rng,n):
    X,p=sample(rng,n);return X,p
def fit(X,variant,fix_h=False):
    gram=None;cross=None;norm=0.
    for x in np.array_split(X,(len(X)+31)//32):
        b,B,odd,F,ga,p=make(x)
        a,A,L=odd
        if variant=='linear':F=F[:,::p,:]
        if fix_h:
            _,dh,_=apply(odd,old_h);b=b-dh;G=F
        else:G=np.concatenate([A,F],axis=1)
        g=G.transpose(1,0,2).reshape(G.shape[1],-1)
        H=(g.conj()@g.T).real;v=(g.conj()@b.reshape(-1)).real
        gram=H if gram is None else gram+H;cross=v if cross is None else cross+v;norm+=np.sum(abs(b)**2)
    scale=np.sqrt(np.diag(gram));M=gram/scale[:,None]/scale;v=cross/scale
    lam,V=eigh(M);idx=lam>1e-10*lam[-1];c=V[:,idx]@((V[:,idx].T@v)/lam[idx]);c/=scale
    return c,int(idx.sum())
def evalfit(X,c,variant,fix_h):
    rows=[]
    for x in np.array_split(X,(len(X)+31)//32):
        b,B,odd,F,ga,p=make(x)
        if variant=='linear':F=F[:,::p,:]
        a,A,L=odd
        if fix_h:hcoef=old_h;fc=c
        else:hcoef=c[:A.shape[1]];fc=c[A.shape[1]:]
        h,dh,Lh=apply(odd,hcoef);sol=np.einsum('bfi,f->bi',F,fc)
        R=b-dh-sol;d=dot(b,B);r1=d-Lh
        rows.append(np.c_[np.linalg.norm(R,axis=1),r1,h,np.linalg.norm(dh,axis=1),np.linalg.norm(b-dh,axis=1)])
    V=np.concatenate(rows);return [stats(V[:,i])for i in range(V.shape[1])]
def run(seed=202612270616,n=640,held=768):
    t=time.time();rng=np.random.default_rng(seed);X,p=collect(rng,n);Y,q=collect(rng,held)
    # exact Gaussian audit for four matching OU cubic terms: h=H3+linear l z. rank div and skew.
    a,b,O,F,G,pcount=make(Y[:16]);av,AG,AL=O
    audits=[]
    v=realnoise(rng,16,N);w=realnoise(rng,16,N)
    for i,sk in enumerate(SK):
        skew=np.max(abs(dot(v,sk.act(Y[:16],w))+dot(w,sk.act(Y[:16],v))))
        if i<4:
            grad=AG[:,7+i,:].copy();grad[:,i0]-=sk.div[i0].real
            err=np.max(abs(grad-G[i]))
        else:err=None
        audits.append(dict(m=sk.m,skew=float(skew),gaussian_exact=float(err)if err is not None else None))
    assert max(x['skew']for x in audits)<1e-10 and max(x['gaussian_exact']for x in audits[:4])<1e-10
    rows=[]
    for variant,fix in [('linear',True),('full',True),('linear',False),('full',False)]:
        cv,rank=fit(X,variant,fix);v=evalfit(Y,cv,variant,fix)
        rows.append(dict(variant=variant,fix_old_h=fix,rank=rank,size=len(cv),coeff=cv.tolist(),held=dict(zip(['vector_residual','Poisson_residual','h','grad_h','current_trial'],v))))
        print(variant,fix,rank,v[0],v[1],time.time()-t,flush=True)
    out=dict(scope='actual original R3 independent passive Gibbs draws; algebraic skew-divergence least squares, no rigorous moment upper',seed=seed,n_train=n,held=held,proposals=[p,q],masses=masses,audits=audits,rows=rows,elapsed=time.time()-t)
    (here/'passive_hodge_trial.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({**out,'rows':[{k:v for k,v in row.items()if k!='coeff'}for row in rows]},indent=2),flush=True)
if __name__=='__main__':run()
