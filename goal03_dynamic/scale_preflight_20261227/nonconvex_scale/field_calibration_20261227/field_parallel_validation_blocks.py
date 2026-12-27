"""Parallel independently seeded blocks of a single frozen static paired validation.
Not a new acceptance gate; no parameter adaptation between blocks. For future roots only."""
from field_strang_resumable import *
from multiprocessing import Pool
from pathlib import Path
def worker(task):
 cfg,folder=task;folder=Path(folder);path=folder/f'block_{cfg["seed"]}.npz';S=initialize(**cfg)
 if path.exists():S=restore(path,cfg)
 total=round(cfg['burn']/cfg['h'])+round(cfg['sample']/cfg['h'])
 S=advance(S,total,path,500)
 return str(path)
def aggregate(folder,manifest):
 folder=Path(folder);parts=[];res=[];iters=[]
 for cfg in manifest['blocks']:
    path=folder/f'block_{cfg["seed"]}.npz'
    with np.load(path,allow_pickle=False)as f:
       meta=json.loads(str(f['meta']));assert meta['config']==cfg and meta['step']==round(cfg['burn']/cfg['h'])+round(cfg['sample']/cfg['h'])
       parts.append(np.stack([f['coarse'],f['fine']]));res.append(meta['solver_residual']);iters.append(meta['iterations'])
 films=np.concatenate(parts,axis=2);assert films.shape[2]==sum(x['n']for x in manifest['blocks'])
 return films,np.max(res,axis=0).tolist(),np.max(iters,axis=0).tolist()
def run(R,r,H,seed,tag,nblocks=4,blockn=8,workers=4,h=.004,burn=8.,sample=20.,resume=False):
 t=time.time();folder=here/f'R{R}_{tag}_{seed}_blocks';folder.mkdir(exist_ok=True)
 cfg=[dict(R=R,r=r,H=H,seed=seed+j,n=blockn,h=h,burn=burn,sample=sample,tag=f'{tag}_block{j}')for j in range(nblocks)]
 M=dict(scope='single frozen static paired protocol with independent block seeds; no tuning, no arrow',R=R,r=r,H=H,seed=seed,tag=tag,blocks=cfg,n=nblocks*blockn)
 p=folder/'MANIFEST.json'
 if p.exists():
    assert resume and json.loads(p.read_text())==M,'frozen manifest mismatch or repeat forbidden'
 else:
    assert not resume;p.write_text(json.dumps(M,indent=2)+'\n')
 with Pool(workers)as pool:paths=pool.map(worker,[(c,str(folder))for c in cfg])
 film,res,it=aggregate(folder,M)
 C=FieldStrang(R,r,H,h);F=FieldStrang(R,r,H,h/2);C.maxres,F.maxres=res;C.it,F.it=it
 mcfg=dict(R=R,r=r,H=H,seed=seed,n=M['n'],h=h,burn=burn,sample=sample,tag=tag)
 S=(C,F,None,None,None,[list(film[0]),list(film[1])],round(burn/h)+round(sample/h),mcfg)
 summarize(S,time.time()-t)
 # keep manifest and per-block checkpoints for independent audit.
def audit():
 folder=here/'field_parallel_artificial_unit';folder.mkdir(exist_ok=True)
 M=dict(blocks=[dict(R=3,r=1.45,H=-2.30,seed=202612270790+j,n=2,h=.004,burn=.008,sample=.04,tag=f'artificial_{j}')for j in range(2)])
 with Pool(2)as p:p.map(worker,[(c,str(folder))for c in M['blocks']])
 film,res,it=aggregate(folder,M)
 checks=[]
 for j,c in enumerate(M['blocks']):
    S=advance(initialize(**c),12);x=np.array(S[5]);checks.append(bool(np.array_equal(film[:,:,j*2:(j+1)*2],x)))
 assert all(checks)
 out=dict(scope='artificial two independent parallel blocks vs serial same-root replay, no physical calibration',checks=checks,combined_shape=list(film.shape),solver_residual=res)
 (here/'field_parallel_validation_blocks_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
 for c in M['blocks']:(folder/f'block_{c["seed"]}.npz').unlink()
 folder.rmdir()
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--audit',action='store_true');p.add_argument('--R',type=int);p.add_argument('--r',type=float);p.add_argument('--H',type=float);p.add_argument('--seed',type=int);p.add_argument('--tag',default='validate_parallel');p.add_argument('--blocks',type=int,default=4);p.add_argument('--blockn',type=int,default=8);p.add_argument('--workers',type=int,default=4);p.add_argument('--resume',action='store_true');a=p.parse_args()
 if a.audit:audit()
 else:run(a.R,a.r,a.H,a.seed,a.tag,a.blocks,a.blockn,a.workers,resume=a.resume)
