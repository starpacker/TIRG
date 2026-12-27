"""R3 static conjugate field derivative at actual frozen passive anchor.
Independent exact-law Gibbs initial draws (floating implementation), paired paths.
No camera/arrow statistics; finite-time tail theorem separate from numerical step sensitivity.
"""
from field_passive_anchor_tangent import *
from passive_gibbs_rejection import weight
from passive_iid_static_certificate import F,lower_exp,up_sqrt
from multiprocessing import Pool
from scipy.stats import t as student

def tail_certificate(r,T):
    r=F(str(r));T=F(str(T));keys,K=modes(3);idx={tuple(k):i for i,k in enumerate(keys)}
    V=[1/(F(int(k))+2)for k in K];gmean=sum(F(int(k))*v for k,v in zip(K,V))
    mom=gmean*gmean;count=0
    for i,p in enumerate(keys):
        for j,q in enumerate(keys):
            k=idx.get(tuple(p+q))
            if k is None:continue
            c=F(int(K[i]+K[j]-K[k]),2);mom+=2*c*c*V[i]*V[j];count+=1
    norm=up_sqrt(3*mom);decay=1/(r*lower_exp(r*T))
    return dict(scope='analytic continuous stationary linear response tail at frozen positive passive mass; not step error',
        n_ordered_triads=count,gaussian_b_second=str(mom),true_b_L2_upper=str(norm),horizon=str(T),g_tail_upper=str(norm*decay),H_tail_upper=str(decay),g_tail_display=float(norm*decay),H_tail_display=float(decay))
def initial(C,seed,n):
    M=C.model;rng=np.random.default_rng(seed);a=[];p=0
    while sum(map(len,a))<n and p<1024:
        X=realnoise(rng,32,C.N)/np.sqrt(C.model.K+2.)
        a.append(X[np.log(rng.random(32))<weight(M,X,C.r,2.)]);p+=32
    X=np.concatenate(a)[:n];assert len(X)==n
    return X,p
def worker(cfg):
    r=cfg['r'];h=cfg['h'];n=cfg['n'];seed=cfg['seed'];C=PassiveAnchor(3,r,h);D=PassiveAnchor(3,r,h/2)
    X,props=initial(C,cfg['initial_seed'],n);X0=X.copy();Y=X.copy();V=np.zeros((2,*X.shape),complex);W=V.copy();rng=np.random.default_rng(seed)
    B=round(cfg['burn']/h);T=round(cfg['total']/h);stride=round(.016/h);samples=[];start=time.time()
    for j in range(T):
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);zc=(D.a*D.c*z1+D.c*z2)/C.c
        X,V=C.step_static_tangent(X,V,zc)
        Y,W=D.step_static_tangent(Y,W,z1);Y,W=D.step_static_tangent(Y,W,z2)
        if j+1>=B and (j+1-B)%stride==0:
            samples.append(np.stack([V[:,:,C.model.i0].real,W[:,:,D.model.i0].real]))
        if j%500==499:print('static tangent',seed,j+1,T,time.time()-start,flush=True)
    a=np.array(samples);p=here/f'R3_passive_response_{seed}'
    out=dict(scope='independent passive static response paired finite-step block',cfg=cfg,initial_proposals=props,shape=list(a.shape),solver_residual=[C.tan_res,D.tan_res],elapsed=time.time()-start)
    p.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),samples=a,initial=X0)
    return str(p.with_suffix('.npz'))
def run(manifest,workers):
    M=json.loads(Path(manifest).read_text());a=[];t=time.time()
    paths=[here/f'R3_passive_response_{c["seed"]}.npz'for c in M['blocks']]
    assert all(not p.exists() for p in paths)
    with Pool(workers)as p:p.map(worker,M['blocks'])
    for f in paths:a.append(np.load(f)['samples'])
    v=np.concatenate(a,axis=3).mean(0);n=v.shape[-1];d=v[1]-v[0];point=v.mean(-1);se=v.std(-1,ddof=1)/np.sqrt(n);dse=d.std(-1,ddof=1)/np.sqrt(n)
    tail=tail_certificate(M['r'],M['burn']);q=float(student.ppf(.975,n-1));rad=q*se[1]+abs(d.mean(-1))+q*dse+np.array([tail['g_tail_display'],tail['H_tail_display']])
    out=dict(scope='paired finite-step static tangent diagnostic; analytic horizon tails; not rigorous continuum numerical/statistical interval',manifest=M,channels=['g_eff','H_eff'],n=n,rows=point.tolist(),SE=se.tolist(),paired_delta=d.mean(-1).tolist(),paired_SE=dse.tolist(),expanded_nominal=[(point[1]-rad).tolist(),(point[1]+rad).tolist()],horizon_tail=tail,
      Hprime_ratio_tangent=float(-point[1,0]/point[1,1]),Hprime_using_independent_iid_Var=float(-point[1,0]/.34529138330171305),elapsed=time.time()-t)
    p=here/'R3_passive_response_result';p.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),chain_means=v);print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--manifest');p.add_argument('--workers',type=int,default=3);p.add_argument('--tail-audit',action='store_true');a=p.parse_args()
    if a.tail_audit:
        out=tail_certificate(1.3109702761792865,6.0);(here/'R3_passive_response_tail.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
    else:run(a.manifest,a.workers)
