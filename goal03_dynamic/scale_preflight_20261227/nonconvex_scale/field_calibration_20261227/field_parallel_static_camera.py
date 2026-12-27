"""Frozen symmetric camera clock audit with independent blocks and resumable raw shell paths.
No five-frame arrow observable; only static SNR and symmetric autocorrelation.
"""
from field_static_camera_match_design import *
from multiprocessing import Pool
from pathlib import Path
def worker(task):
    c,folder,resume=task;R=c['R'];r=c['r'];H=c['H'];h=c['h'];n=c['n'];seed=c['seed']
    C=FieldStrang(R,r,H,h);rng=np.random.default_rng(seed);idx=[np.flatnonzero(C.model.K==k)for k in SHELLS];B=round(c['burn']/h);T=B+round(c['sample']/h);stride=max(1,round(.004/h));p=Path(folder)/f'block_{seed}.npz';ck=p.with_name(p.stem+'_checkpoint.npz')
    if p.exists():
        assert resume
        with np.load(p,allow_pickle=False)as z:assert json.loads(str(z['meta']))['cfg']==c
        return str(p)
    if ck.exists():
        assert resume
        with np.load(ck,allow_pickle=False)as z:
            meta=json.loads(str(z['meta']));assert meta['cfg']==c;start=meta['step'];rng.bit_generator.state=meta['rng'];C.maxres,C.it=meta['res'],meta['it'];X=z['X'].copy();out=[list(z[f'shell{k}'])for k in SHELLS]
    else:X=C.initial(rng,n);out=[[]for _ in SHELLS];start=0
    st=time.time()
    for j in range(start,T):
        X=C.prop(X,rng)
        if j>=B and (j-B)%stride==0:
            for i,ix in enumerate(idx):out[i].append(X[:,ix].copy())
        if (j+1)%1000==0 or j+1==T:
            tmp=ck.with_suffix('.tmp.npz');meta=dict(cfg=c,step=j+1,rng=rng.bit_generator.state,res=C.maxres,it=C.it);np.savez_compressed(tmp,meta=np.array(json.dumps(meta)),X=X,**{f'shell{k}':np.array(a)for k,a in zip(SHELLS,out)});tmp.replace(ck)
            print('static camera block',R,seed,j+1,T,time.time()-st,flush=True)
    np.savez_compressed(p,meta=np.array(json.dumps(dict(cfg=c,step=T,res=C.maxres))),**{f'shell{k}':np.array(a)for k,a in zip(SHELLS,out)});return str(p)
def run(manifest,workers,resume=False):
    path=Path(manifest);m=json.loads(path.read_text());assert m['static_holdout_qualified'] is True
    folder=here/f'R{m["R"]}_parallel_static_camera_{m["seed"]}_blocks';folder.mkdir(exist_ok=True);f=folder/'MANIFEST.json'
    if f.exists():assert resume and json.loads(f.read_text())==m
    else:assert not resume;f.write_text(json.dumps(m,indent=2)+'\n')
    st=time.time()
    with Pool(workers)as p:paths=p.map(worker,[(c,str(folder),resume)for c in m['blocks']])
    parts=[[]for k in SHELLS];res=[]
    for path,c in zip(paths,m['blocks']):
        with np.load(path,allow_pickle=False)as z:
            meta=json.loads(str(z['meta']));assert meta['cfg']==c and meta['step']==round(c['burn']/c['h'])+round(c['sample']/c['h']);res.append(meta['res'])
            for i,k in enumerate(SHELLS):parts[i].append(z[f'shell{k}'].copy())
    A=[np.concatenate(p,axis=1)for p in parts];n=A[0].shape[1];assert n==sum(c['n']for c in m['blocks'])
    noise={int((k-1487)/500):float(v)for k,v in S.noise().items()};cams={name:[list(k)for k in S.camera(name)]for name in ['A','B']};rows=metrics(A,.004,noise);jk=[]
    for j in range(n):
        z=metrics([np.delete(x,j,axis=1)for x in A],.004,noise);jk.append([[r['S'],r['SNR'],r['tau_symmetric'] if r['tau_symmetric'] is not None else np.nan,r['frame_over_tau'] if r['frame_over_tau'] is not None else np.nan]for r in z])
    jk=np.array(jk);se=np.sqrt((n-1)/n*np.sum((jk-jk.mean(0))**2,axis=0));out=dict(scope='independent static/lag-symmetric camera clock only; pooled frozen independent blocks, no arrows',R=m['R'],r=m['r'],H=m['H'],seed=m['seed'],n=n,h=m['h'],burn=m['burn'],sample=m['sample'],noise=noise,cameras=cams,rows=rows,jackknife_SE_S_SNR_tau_frame_ratio=se.tolist(),max_residual=max(res),elapsed=time.time()-st)
    p=here/f'R{m["R"]}_static_camera_{m["seed"]}';p.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),**{f'shell{k}':v for k,v in zip(SHELLS,A)});print(out,flush=True)
def audit():
    c=dict(R=3,r=1.45,H=-2.3,seed=202612270889,n=2,h=.002,burn=.004,sample=.020);folder=here/'parallel_camera_artificial';folder.mkdir(exist_ok=True)
    p=worker((c,str(folder),False));C=FieldStrang(c['R'],c['r'],c['H'],c['h']);rng=np.random.default_rng(c['seed']);X=C.initial(rng,c['n']);out=[[]for _ in SHELLS];idx=[np.flatnonzero(C.model.K==k)for k in SHELLS]
    for j in range(12):
        X=C.prop(X,rng)
        if j>=2 and (j-2)%2==0:
            for i,ix in enumerate(idx):out[i].append(X[:,ix].copy())
    with np.load(p)as z:assert all(np.array_equal(z[f'shell{k}'],np.array(a))for k,a in zip(SHELLS,out))
    for f in folder.iterdir():f.unlink()
    folder.rmdir();result=dict(scope='12-step artificial camera worker versus serial bitwise replay, no physical sample',seed=c['seed'],exact=True);(here/'field_parallel_static_camera_audit.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--audit',action='store_true');p.add_argument('--manifest');p.add_argument('--workers',type=int,default=4);p.add_argument('--resume',action='store_true');a=p.parse_args()
    if a.audit:audit()
    else:run(a.manifest,a.workers,a.resume)
