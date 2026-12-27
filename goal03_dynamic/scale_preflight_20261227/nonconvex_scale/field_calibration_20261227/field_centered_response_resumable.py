"""Static passive response for matched anchor; generic centered source with strict fallback and checkpoints.
No physical arrow. Run only with previously validated mass and frozen manifest.
"""
from R4_centered_response_replay import RobustCentered
from field_static_tangent import *
from passive_gibbs_rejection import weight
from multiprocessing import Pool
from scipy.stats import t as student
from pathlib import Path
class CenteredBlock(RobustCentered):
    def __init__(self,R,r,h,center):
        super().__init__(R,r,h);self.center=center
    def step_static_tangent(self,X,V,z,tol=1e-12):
        U=V.copy();U[0]+=self.h/2*self.b0(X)
        F=self.model.field(X);Y=self.solve(self.a*X+self.beta*self.D(X)+self.c*z,tol=tol)
        rhs=self.a*U+self.beta*self.dd(F,U)
        rhs[0,:,self.model.i0]-=2*self.beta[self.model.i0]*self.center
        rhs[1,:,self.model.i0]+=2*self.beta[self.model.i0]
        T=self.solve_tan(Y,rhs);T[0]+=self.h/2*self.b0(Y)
        return Y,T
def initial(C,m,seed,n,cap=65536):
    rng=np.random.default_rng(seed);M=C.model;a=[];p=0
    while sum(map(len,a))<n and p<cap:
        X=realnoise(rng,32,C.N)/np.sqrt(M.K+m);a.append(X[np.log(rng.random(32))<weight(M,X,C.r,m)]);p+=32
    X=np.concatenate(a)[:n]
    if len(X)!=n:raise RuntimeError('frozen initial rejection cap exhausted')
    return X,p
def checkpoint(path,C,D,rng,X,Y,V,W,X0,samples,j,cfg,prop):
    meta=dict(cfg=cfg,j=j,rng=rng.bit_generator.state,initial_proposals=prop,root_recovery=[C.recovery,D.recovery],root_residual=[C.maxres,D.maxres],tangent_residual=[getattr(C,'tan_res',0.),getattr(D,'tan_res',0.)],iterations=[C.it,D.it])
    tmp=path.with_suffix('.tmp.npz');np.savez_compressed(tmp,meta=np.array(json.dumps(meta)),X=X,Y=Y,V=V,W=W,X0=X0,samples=np.array(samples));tmp.replace(path)
def worker(task):
    cfg,folder,resume=task;R=cfg['R'];r=cfg['r'];m=cfg['m'];center=cfg['center'];h=cfg['h'];n=cfg['n'];seed=cfg['seed']
    C=CenteredBlock(R,r,h,center);D=CenteredBlock(R,r,h/2,center);rng=np.random.default_rng(seed)
    p=Path(folder)/f'block_{seed}.npz';ck=p.with_name(p.stem+'_checkpoint.npz')
    if p.exists():
        assert resume
        with np.load(p,allow_pickle=False)as f:assert json.loads(str(f['meta']))['cfg']==cfg
        return str(p)
    if ck.exists():
        assert resume
        with np.load(ck,allow_pickle=False)as z:
            meta=json.loads(str(z['meta']));assert meta['cfg']==cfg;rng.bit_generator.state=meta['rng'];start=meta['j'];prop=meta['initial_proposals'];C.recovery,D.recovery=meta['root_recovery'];C.maxres,Fres=meta['root_residual'];D.maxres=Fres;C.tan_res,D.tan_res=meta['tangent_residual'];C.it,D.it=meta['iterations'];X,Y,V,W,X0=[z[k].copy()for k in ['X','Y','V','W','X0']];samples=list(z['samples'])
    else:
        X,prop=initial(C,m,cfg['initial_seed'],n);X0=X.copy();Y=X.copy();V=np.zeros((2,*X.shape),complex);W=V.copy();samples=[];start=0
    B=round(cfg['burn']/h);T=round(cfg['total']/h);stride=round(.016/h);t=time.time()
    for j in range(start,T):
        C.coarse_index=D.coarse_index=j
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);zc=(D.a*D.c*z1+D.c*z2)/C.c
        X,V=C.step_static_tangent(X,V,zc);Y,W=D.step_static_tangent(Y,W,z1);Y,W=D.step_static_tangent(Y,W,z2)
        if j+1>=B and (j+1-B)%stride==0:samples.append(np.stack([V[:,:,C.model.i0].real,W[:,:,D.model.i0].real]))
        if (j+1)%500==0 or j+1==T:
            checkpoint(ck,C,D,rng,X,Y,V,W,X0,samples,j+1,cfg,prop);print('static centered block',R,seed,j+1,T,len(C.recovery),len(D.recovery),time.time()-t,flush=True)
    a=np.array(samples);assert len(a)==(T-B)//stride+1
    out=dict(cfg=cfg,initial_proposals=prop,shape=list(a.shape),elapsed=time.time()-t,root_recovery=[C.recovery,D.recovery],root_residual=[C.maxres,D.maxres],tangent_residual=[C.tan_res,D.tan_res])
    np.savez_compressed(p,samples=a,initial=X0,meta=np.array(json.dumps(out)));return str(p)
def run(manifest,workers,resume=False):
    path=Path(manifest);M=json.loads(path.read_text());assert M['passive_static_qualified'] is True
    folder=here/f'R{M["R"]}_static_centered_{M["seed"]}_blocks';folder.mkdir(exist_ok=True);mf=folder/'MANIFEST.json'
    if mf.exists():assert resume and json.loads(mf.read_text())==M
    else:assert not resume;mf.write_text(json.dumps(M,indent=2)+'\n')
    t=time.time()
    with Pool(workers)as p:paths=p.map(worker,[(c,str(folder),resume)for c in M['blocks']])
    a=[];receipt=[]
    for path in paths:
        with np.load(path,allow_pickle=False)as z:a.append(z['samples'].copy());receipt.append(json.loads(str(z['meta'])))
    v=np.concatenate(a,axis=3).mean(0);n=v.shape[-1];assert n==sum(c['n']for c in M['blocks'])
    d=v[1]-v[0];point=v.mean(-1);se=v.std(-1,ddof=1)/np.sqrt(n);dse=d.std(-1,ddof=1)/np.sqrt(n);q=float(student.ppf(.975,n-1))
    tail=M['horizon_tail'];rad=q*se[1]+abs(d.mean(-1))+q*dse+np.array([tail['g'],tail['H']])
    c=M['center'];hp=float(-c-point[1,0]/point[1,1]);Hstat=M.get('independent_static_Var')
    out=dict(scope='paired finite-step centered static derivative diagnostic; analytic horizon tail but numerical/statistical nominal',manifest=M,n=n,rows=point.tolist(),SE=se.tolist(),paired_delta=d.mean(-1).tolist(),paired_SE=dse.tolist(),expanded_nominal=[(point[1]-rad).tolist(),(point[1]+rad).tolist()],Hprime_eff_using_tangent=hp,Hprime_phys_using_tangent=hp/(M['R']/3)**3,static_Var_check=Hstat,Hprime_eff_using_static_Var=float(-c-point[1,0]/Hstat)if Hstat else None,blocks=receipt,elapsed=time.time()-t)
    p=here/f'R{M["R"]}_static_centered_{M["seed"]}_result';p.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),chain_means=v);print(out,flush=True)
def audit():
    rng=np.random.default_rng(202612270879);R=5;r=-1.9555710196119773;center=511.06621170228266;h=.004;eps=1e-6;C=CenteredBlock(R,r,h,center);X=C.initial(rng,3);V=np.zeros((2,*X.shape),complex);F=[]
    for j in range(2):
        P=FieldTangent(R,r,(-center if j==0 else 1)*eps,h);N=FieldTangent(R,r,-(-center if j==0 else 1)*eps,h);P.model.g=eps if j==0 else 0;N.model.g=-eps if j==0 else 0;F.append((P,N,X.copy(),X.copy()))
    for _ in range(5):
        z=realnoise(rng,len(X),C.N);X,V=C.step_static_tangent(X,V,z);F=[(P,N,P.step_precise(Y,z),N.step_precise(W,z))for P,N,Y,W in F]
    D=np.array([(Y-W)/(2*eps)for P,N,Y,W in F]);err=np.max(abs(D-V));assert err<1e-7
    o=dict(scope='5-step artificial R5 centered static FD implementation audit; no physical validation',seed=202612270879,max_error=float(err));(here/'field_centered_response_resumable_audit.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--manifest');p.add_argument('--workers',type=int,default=2);p.add_argument('--resume',action='store_true');p.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.audit:audit()
    else:run(a.manifest,a.workers,a.resume)
