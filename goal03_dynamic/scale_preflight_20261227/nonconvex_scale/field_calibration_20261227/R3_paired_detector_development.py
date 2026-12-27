"""Development only: two-sided passive base and direct detector score moments.
No driven movies. Discrete reversibility is not assumed exact. Resume same
frozen root from atomic stage checkpoints, retaining path memmaps until archived.
"""
from field_weak_combined_known_base import *
from R3_matched_weak_witness_development import initial, MODES,NOISE,SEL
from paired_detector_weak_score import signed,noise_moments
from camera_bounded_closure_witness import witness
from bounded_closure_witness_tangent import coefficients
from multiprocessing import Pool
from scipy.stats import t
from pathlib import Path
import os
def save_json(p,d):
    q=p.with_suffix('.tmp');q.write_text(json.dumps(d,indent=2)+'\n');q.replace(p)
def state(C):return dict(recovery=C.recovery,res=C.maxres,tres=getattr(C,'tan_res',0.),it=C.it)
def restore(C,d):C.recovery=d['recovery'];C.maxres=d['res'];C.tan_res=d['tres'];C.it=d['it']
def base_step(C,X,z):return C.solve(C.a*X+C.beta*C.D(X)+C.c*z,tol=1e-12)
def worker(task):
    cfg,folder,resume=task;n=cfg['n'];h=cfg['h'];r=cfg['r'];c=cfg['c'];seed=cfg['seed']
    C=KnownBaseCombined(3,r,h,c);D=KnownBaseCombined(3,r,h/2,c)
    N=round((2*cfg['history']+cfg['sample'])/h);B=round(cfg['history']/h);L=round(cfg['sample']/h)
    assert h==.004 and cfg['stride']==.020 and N==2*B+L
    dir=Path(folder)/str(seed);dir.mkdir(exist_ok=True);output=dir/'receipt.npz';base=dir/'base.json';tan=dir/'tangent_checkpoint.npz'
    if output.exists():
        assert resume
        with np.load(output,allow_pickle=False)as a:assert json.loads(str(a['meta']))['cfg']==cfg
        return str(output)
    shape=[(N+1,n,C.N),(2*N+1,n,C.N)]
    if base.exists():
        assert resume;meta=json.loads(base.read_text());assert meta['cfg']==cfg
        paths=[np.memmap(dir/f'base_{i}.dat',dtype=np.complex128,mode='r+',shape=s)for i,s in enumerate(shape)]
        rng=np.random.default_rng(seed);rng.bit_generator.state=meta['rng'];start=meta['step'];prop=meta['initial_proposals'];restore(C,meta['states'][0]);restore(D,meta['states'][1])
    else:
        assert not resume
        paths=[np.memmap(dir/f'base_{i}.dat',dtype=np.complex128,mode='w+',shape=s)for i,s in enumerate(shape)]
        X,prop=initial(C,cfg['initial_seed'],n);paths[0][0]=paths[1][0]=X
        rng=np.random.default_rng(seed);start=0
        for p in paths:p.flush()
        save_json(base,dict(cfg=cfg,step=0,rng=rng.bit_generator.state,initial_proposals=prop,states=[state(C),state(D)]))
    st=time.time()
    for j in range(start,N):
        C.coarse_index=D.coarse_index=j;z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);zc=(D.a*D.c*z1+D.c*z2)/C.c
        paths[0][j+1]=base_step(C,paths[0][j],zc)
        paths[1][2*j+1]=base_step(D,paths[1][2*j],z1)
        paths[1][2*j+2]=base_step(D,paths[1][2*j+1],z2)
        if (j+1)%500==0 or j+1==N:
            for p in paths:p.flush()
            save_json(base,dict(cfg=cfg,step=j+1,rng=rng.bit_generator.state,initial_proposals=prop,states=[state(C),state(D)]))
            print('paired passive base',seed,j+1,N,time.time()-st,flush=True)
    # Tangent arrays: levels, time orientation, V/W, central-frame, chain, camera representative.
    ix=[C.model.idx[k]for k in MODES]
    if tan.exists():
        assert resume
        with np.load(tan,allow_pickle=False)as a:
            m=json.loads(str(a['meta']));assert m['cfg']==cfg;start=m['step'];V=a['V'].copy();W=a['W'].copy();F=a['F'].copy();restore(C,m['states'][0]);restore(D,m['states'][1])
    else:
        V=np.zeros((2,2,n,C.N),complex);W=V.copy();F=np.zeros((2,2,2,L+1,n,len(ix)),complex);start=0
    end=B+L
    for j in range(start,end):
        C.coarse_index=D.coarse_index=j
        for a,Q in enumerate([C,D]):
            s=a+1; assert s in (1,2);p=paths[a]
            for b in range(2):
                for k in range(s):
                    loc=s*j+k if b==0 else s*(N-j)-k;dst=loc+(1 if b==0 else -1)
                    V[a,b],W[a,b]=Q.step_known(p[loc],p[dst],V[a,b],W[a,b])
                pos=j+1 if b==0 else N-j-1
                if B<=pos<=B+L:
                    F[a,b,0,pos-B]=V[a,b][:,ix];F[a,b,1,pos-B]=W[a,b][:,ix]
        if (j+1)%500==0 or j+1==end:
            tmp=tan.with_suffix('.tmp.npz');np.savez_compressed(tmp,meta=json.dumps(dict(cfg=cfg,step=j+1,states=[state(C),state(D)])),V=V,W=W,F=F);tmp.replace(tan)
            print('paired known tangents',seed,j+1,end,time.time()-st,flush=True)
    # Store camera representatives and both derivatives for all central frames.
    X=np.stack([p[s*B:s*(B+L)+1:s][:,:,ix] for s,p in enumerate(paths,start=1)])
    assert X.shape==(2,L+1,n,4)
    rng=np.random.default_rng(cfg['noise_seed']);starts=np.arange(0,L-3,5);assert len(starts)==round(cfg['sample']/cfg['stride'])
    moments=[];raw_eta=[]
    for j in starts:
        q=np.stack([realnoise(rng,n,C.N)[:,ix]*np.sqrt(NOISE)for _ in range(5)],axis=0).transpose(1,0,2)
        raw_eta.append(q)
        rows=[]
        for a in range(2):
            x=X[a,j:j+5].transpose(1,0,2);vm=F[a,0,0,j:j+5].transpose(1,0,2);vp=F[a,1,0,j:j+5].transpose(1,0,2);wm=F[a,0,1,j:j+5].transpose(1,0,2);wp=F[a,1,1,j:j+5].transpose(1,0,2)
            rows.append(eval_movie(x,vm,vp,wm,wp,q))
        moments.append(np.stack(rows))
    meta=dict(cfg=cfg,initial_proposals=prop,n_movies=len(starts),states=[state(C),state(D)],elapsed=time.time()-st)
    tmp=output.with_suffix('.tmp.npz');np.savez_compressed(tmp,meta=json.dumps(meta),moments=np.array(moments),X=X,F=F,eta=np.array(raw_eta),starts=starts);tmp.replace(output);return str(output)
def eval_movie(X,Vm,Vp,Wm,Wp,eta):
    rows=[]
    for name in ['A','B']:
        ix=SEL[name];x=X[...,ix];vm=Vm[...,ix];vp=Vp[...,ix];wm=Wm[...,ix];wp=Wp[...,ix];e=eta[...,ix];nu=NOISE[ix]
        y=x+e;f=witness(y,name);z=np.zeros_like(x)
        d1,d2=signed(e,vm,vp,wm,wp,nu);m1,m2=noise_moments(vm,vp,wm,wp,nu)
        a=coefficients(y,np.stack([vm,z]),np.stack([wm,z,z]),name)
        b=coefficients(y,np.stack([vp,z]),np.stack([wp,z,z]),name)
        k=3 if name=='A' else 1;d=d2 if name=='A' else d1;m=m2 if name=='A' else m1
        rows.append(np.stack([f*f,.5*(a[k]-b[k]),m,.5*f*d],axis=0))
    return np.stack(rows)
def aggregate(M,files):
    raw=[];meta=[]
    for p in files:
        with np.load(p,allow_pickle=False)as a:raw.append(a['moments'].copy());meta.append(json.loads(str(a['meta'])))
    A=np.concatenate(raw,axis=-1);n=A.shape[-1];assert n==M['n'];x=A.mean(0);se=x.std(-1,ddof=1)/np.sqrt(n);p=x.mean(-1)
    delta=x[1]-x[0];dse=delta.std(-1,ddof=1)/np.sqrt(n);d=delta.mean(-1)
    e=np.array(M.get('signed_L2_history_upper',[0.,0.]))
    q=float(t.ppf(.975,n-1));rad=q*se[1]+abs(d)+q*dse
    ml=np.maximum(0,abs(p[1,:,1])-rad[:,1]);gu=p[1,:,0]+rad[:,0];su=np.maximum(0,p[1,:,2]+rad[:,2])
    lo=.5*np.maximum(0,2*ml/np.sqrt(gu)-e)**2;hi=.5*(np.sqrt(su)+e)**2
    out=dict(scope='development-only two-sided discrete base, conditional Gaussian exact score moment, history conditional, numerical/nominal not certified',manifest=M,n=n,n_movies_per_chain=len(A),metrics=['f2','pathwise_signed_m_over2','signed_score_noise_second_moment','noise_score_witness_m_over2'],level_mean=p.tolist(),SE=se.tolist(),paired_delta=d.tolist(),paired_SE=dse.tolist(),finite_history_point_variational_lower=(2*p[1,:,1]**2/p[1,:,0]).tolist(),finite_history_point_Jensen_upper=(p[1,:,2]/2).tolist(),expanded_nominal_plus_history_estimated_coefficient_range=[lo.tolist(),hi.tolist()],block_meta=meta)
    return out
def run(manifest,workers,resume,storage_root="."):
    M=json.loads(Path(manifest).read_text());assert M['R']==3 and M['development_only'] is True
    folder=Path(storage_root)/M['base_folder'];folder.mkdir(parents=True,exist_ok=True);mf=folder/'MANIFEST.json'
    if mf.exists():assert resume and json.loads(mf.read_text())==M
    else:assert not resume;save_json(mf,M)
    with Pool(workers)as p:files=p.map(worker,[(x,str(folder),resume)for x in M['blocks']])
    d=aggregate(M,files);save_json(here/f'R3_paired_detector_{M["seed"]}_result.json',d);print(d,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--manifest',required=True);p.add_argument('--workers',type=int,default=2);p.add_argument('--resume',action='store_true');p.add_argument('--storage-root',default='.');a=p.parse_args();run(a.manifest,a.workers,a.resume,a.storage_root)
