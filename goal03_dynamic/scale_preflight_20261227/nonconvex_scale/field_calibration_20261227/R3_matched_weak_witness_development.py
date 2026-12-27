"""Prospective passive weak-derivative pilot, fixed bounded closure witnesses.
No finite-active movie; no fitting c/witness from response; development only.
Same-root checkpointed 2-variable tangent, paired coarse/fine innovations.
"""
from field_weak_second_tangent import *
from bounded_closure_witness_tangent import coefficients
from passive_gibbs_rejection import weight
from camera_bounded_closure_witness import witness
from multiprocessing import Pool
from scipy.stats import t as student
from pathlib import Path
MODES=[(1,0,0),(-1,-1,0),(1,2,0),(2,1,0)]
NOISE=np.array([.0007476619160650642,.00043839161449976796,.0002236587457687685,.0002236587457687685])
SEL={'A':[0,1,2],'B':[0,1,3]}
def initial(C,seed,n):
    M=C.model;rng=np.random.default_rng(seed);a=[];p=0
    while sum(map(len,a))<n and p<4096:
        X=realnoise(rng,32,C.N)/np.sqrt(M.K+2);a.append(X[np.log(rng.random(32))<weight(M,X,C.r,2.)]);p+=32
    X=np.concatenate(a)[:n];assert len(X)==n
    return X,p
def movie_coeff(X,V,W,eta):
    X=X+eta;co=[]
    for name in ['A','B']:
        ix=SEL[name];a=coefficients(X[...,ix],V[...,ix],W[...,ix],name)
        anti=coefficients(-X[...,ix],V[...,ix],-W[...,ix],name)
        # exact baseline sign symmetry: odd perturbation variables g,H flip; average antithetic,
        # count one initial chain, never 2x. No artificial forcing of allowed coefficients.
        err=np.max(abs(anti-a*np.array([1,-1,-1,1,1,1])[:,None]*(1 if name=='A' else -1)))
        assert err<1e-8
        co.append((a+anti)/2)
    return np.stack(co)
def worker(task):
    cfg,folder,resume=task;h=cfg['h'];n=cfg['n'];r=cfg['r'];seed=cfg['seed']
    C=WeakSecond(3,r,h);D=WeakSecond(3,r,h/2);rng=np.random.default_rng(seed);nr=np.random.default_rng(cfg['noise_seed'])
    ix=[C.model.idx[k]for k in MODES];B=round(cfg['burn']/h);T=B+round(cfg['sample']/h);fstride=round(.004/h);stride=round(cfg['movie_stride']/h);assert fstride*h==.004 and stride%fstride==0
    p=Path(folder)/f'block_{seed}.npz';ck=p.with_name(p.stem+'_checkpoint.npz')
    if p.exists():
        assert resume
        with np.load(p,allow_pickle=False)as z:assert json.loads(str(z['meta']))['cfg']==cfg
        return str(p)
    if ck.exists():
        assert resume
        with np.load(ck,allow_pickle=False)as z:
            meta=json.loads(str(z['meta']));assert meta['cfg']==cfg;start=meta['step'];prop=meta['initial_proposals'];rng.bit_generator.state=meta['rng'];nr.bit_generator.state=meta['nr']
            X,Y,V,W,Vf,Wf,X0=[z[k].copy()for k in ['X','Y','V','W','Vf','Wf','X0']]
            C.recovery,D.recovery=meta['recovery'];C.maxres,D.maxres=meta['res'];C.tan_res,D.tan_res=meta['tres'];C.it,D.it=meta['it']
            films=[[list(z[f'f_{i}_{j}'])for j in range(3)]for i in range(2)];out=list(z['out']);times=list(z['times'])
    else:
        X,prop=initial(C,cfg['initial_seed'],n);X0=X.copy();Y=X.copy();V=np.zeros((2,*X.shape),complex);W=np.zeros((3,*X.shape),complex);Vf=V.copy();Wf=W.copy();films=[[[],[],[]],[[],[],[]]];out=[];times=[];start=0
    st=time.time()
    for j in range(start,T):
        C.coarse_index=D.coarse_index=j;z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);zc=(D.a*D.c*z1+D.c*z2)/C.c
        X,V,W=C.step_weak(X,V,W,zc);Y,Vf,Wf=D.step_weak(Y,Vf,Wf,z1);Y,Vf,Wf=D.step_weak(Y,Vf,Wf,z2)
        t=j+1
        if t%fstride==0:
            for lev,(P,Q,U)in enumerate([(X,V,W),(Y,Vf,Wf)]):
                for k,a in enumerate([P[...,ix],Q[...,ix],U[...,ix]]):
                    films[lev][k].append(a.copy());films[lev][k]=films[lev][k][-5:]
            movie_start=t-4*fstride
            if movie_start>=B and (movie_start-B)%stride==0 and len(films[0][0])==5:
                eta=np.stack([realnoise(nr,n,C.N)[:,ix]*np.sqrt(NOISE)for _ in range(5)],axis=1)
                data=[]
                for lev in range(2):
                    x=np.stack(films[lev][0],axis=1);v=np.stack(films[lev][1],axis=2);w=np.stack(films[lev][2],axis=2)
                    data.append(movie_coeff(x,v,w,eta))
                out.append(np.stack(data));times.append(movie_start*h)
        if (j+1)%500==0 or j+1==T:
            meta=dict(cfg=cfg,step=j+1,initial_proposals=prop,rng=rng.bit_generator.state,nr=nr.bit_generator.state,recovery=[C.recovery,D.recovery],res=[C.maxres,D.maxres],tres=[C.tan_res,D.tan_res],it=[C.it,D.it])
            tmp=ck.with_suffix('.tmp.npz');np.savez_compressed(tmp,meta=np.array(json.dumps(meta)),X=X,Y=Y,V=V,W=W,Vf=Vf,Wf=Wf,X0=X0,out=np.array(out),times=np.array(times),**{f'f_{i}_{k}':np.array(films[i][k])for i in range(2)for k in range(3)});tmp.replace(ck)
            print('weak development',seed,j+1,T,len(out),time.time()-st,flush=True)
    A=np.array(out);assert A.ndim==5 and A.shape[1:]==(2,2,6,n)
    outmeta=dict(cfg=cfg,n_movies=len(A),initial_proposals=prop,elapsed=time.time()-st,res=[C.maxres,D.maxres],tres=[C.tan_res,D.tan_res],recovery=[C.recovery,D.recovery])
    np.savez_compressed(p,meta=np.array(json.dumps(outmeta)),coeff=A,times=np.array(times),initial=X0);return str(p)
def aggregate(manifest,files):
    raw=[];meta=[];times=None
    for p in files:
        with np.load(p,allow_pickle=False)as f:
            if times is None:times=f['times'].copy()
            else:assert np.array_equal(times,f['times'])
            raw.append(f['coeff'].copy());meta.append(json.loads(str(f['meta'])))
    A=np.concatenate(raw,axis=-1);n=A.shape[-1];assert n==manifest['n'];c=manifest['Hprime_eff'];ci=manifest['Hprime_development_bracket']
    avg=A.mean(0);assert avg.shape==(2,2,6,n)
    def endpoints(c):
        return np.stack([avg[:,0,3,:]+c*avg[:,0,4,:],avg[:,1,1,:]],axis=1)
    def summarize(x):
        q=x[1]-x[0];return dict(level_mean=x.mean(-1).tolist(),level_SE=(x.std(-1,ddof=1)/np.sqrt(n)).tolist(),paired_delta=q.mean(-1).tolist(),paired_SE=(q.std(-1,ddof=1)/np.sqrt(n)).tolist())
    # coefficients of E f, not signed density coefficients or full KL
    w1=A[times<manifest['burn']+manifest['sample']/2].mean(0);w2=A[times>=manifest['burn']+manifest['sample']/2].mean(0)
    out=dict(scope='matched passive weak derivative developmental numerical diagnostic only; no true invariant/tangent-horizon/continuum or KL certificate',manifest=manifest,n=n,n_movies_per_chain=len(A),coefficient_names=['base','g','H','gg','gH','HH'],all_coefficients=summarize(avg),
    target=summarize(endpoints(c)),c_endpoints=[summarize(endpoints(t))for t in ci],
    first_second_half_average=[w1.mean(-1).tolist(),w2.mean(-1).tolist()],raw_block_meta=meta)
    return out
def run(manifest,workers,resume=False):
    M=json.loads(Path(manifest).read_text());assert M['R']==3 and M['static_and_witness_frozen'] is True
    folder=here/f'R3_matched_weak_dev_{M["seed"]}_blocks';folder.mkdir(exist_ok=True);p=folder/'MANIFEST.json'
    if p.exists():assert resume and json.loads(p.read_text())==M
    else:assert not resume;p.write_text(json.dumps(M,indent=2)+'\n')
    with Pool(workers)as pool:paths=pool.map(worker,[(c,str(folder),resume)for c in M['blocks']])
    out=aggregate(M,paths);(here/f'R3_matched_weak_dev_{M["seed"]}_result.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--manifest',required=True);p.add_argument('--workers',type=int,default=2);p.add_argument('--resume',action='store_true');a=p.parse_args();run(a.manifest,a.workers,a.resume)
