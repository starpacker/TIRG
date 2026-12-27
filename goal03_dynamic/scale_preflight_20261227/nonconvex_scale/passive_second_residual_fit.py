"""Independent physical static fit after exact leading second Hodge correction.
No active movie and no certified moment."""
from passive_second_mehler import *
def make3(X):
    j,R,even,F,s,hc,R1,gc,a=make2(X);S=SecondLead()
    G0=S.G0(X);lead=-S.sk.act(X,G0);ell,grad,F2C=S.eval(X,S.C(X));R2=R-lead-F2C
    return R2,even,F,grad,j,hc,R1
def collect3(rng,n):
    X,p=sample(rng,n);rows=[make3(x)for x in np.array_split(X,(n+31)//32)]
    return [tuple(np.concatenate([r[i][j]for r in rows])for j in range(3))if i==1 else np.concatenate([r[i]for r in rows])for i in range(len(rows[0]))],p
def regfit(G,y,cut):
    g=G.transpose(1,0,2).reshape(G.shape[1],-1);M=(g.conj()@g.T).real;v=(g.conj()@y.reshape(-1)).real;sc=np.sqrt(np.diag(M));H=M/sc[:,None]/sc;la,V=eigh(H);idx=la>cut*la[-1]
    co=V[:,idx]@((V[:,idx].T@(v/sc))/la[idx]);return co/sc,int(idx.sum())
def run(seed=202612270624,n=256,held=256):
    rng=np.random.default_rng(seed);t=time.time();T,p=collect3(rng,n);Y,q=collect3(rng,held)
    R,even,F,grad,j,hc,R1=T;G=even[1];ng=G.shape[1];cfg=[]
    for label,features in [('gradient',G),('gradient_skew',np.concatenate([G,F],axis=1))]:
        for cut in [1e-6,1e-8]:
            co,rank=regfit(features,R,cut);cfg.append((label,cut,co,rank))
    R,even,F,grad,j,hc,R1=Y;results=[]
    for name,cut,co,rank in cfg:
        feat=even[1] if name=='gradient'else np.concatenate([even[1],F],axis=1)
        err=R-np.einsum('bfi,f->bi',feat,co)
        corr=np.einsum('bfi,f->bi',even[1],co[:ng])
        results.append(dict(name=name,cut=cut,rank=rank,coeff=co.tolist(),residual=stats(np.linalg.norm(err,axis=1)),total_gradient=stats(np.linalg.norm(grad+corr,axis=1))))
    out=dict(scope='actual original physical passive Gibbs second residual after exact leading correction, independent static diagnostics, no cert',seed=seed,train=n,held=held,proposals=[p,q],base_residual=stats(np.linalg.norm(R,axis=1)),rows=results,elapsed=time.time()-t)
    (here/'passive_second_residual_fit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({**out,'rows':[{k:v for k,v in r.items()if k!='coeff'}for r in results]},indent=2),flush=True)
if __name__=='__main__':run()
