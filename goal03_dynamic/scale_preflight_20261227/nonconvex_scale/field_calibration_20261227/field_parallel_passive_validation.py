"""Passive matched-mass independent validation using resumable same-root block kernel.
Exact symmetry zero mean for S0; no pooling preflight, no H/g arrows.
"""
import field_strang_resumable as S
from field_passive_anchor_validation import *
from multiprocessing import Pool
from pathlib import Path
class PurePassive(PassiveAnchor):
    def __init__(self,R,r,H,h):
        assert H==0
        super().__init__(R,r,h)
def worker(task):
    cfg,folder,resume=task;S.FieldStrang=PurePassive
    folder=Path(folder);path=folder/f'block_{cfg["seed"]}.npz'
    if path.exists():
        assert resume
        st=S.restore(path,cfg)
    else:st=S.initialize(**cfg)
    total=round(cfg['burn']/cfg['h'])+round(cfg['sample']/cfg['h']);S.advance(st,total,path,500);return str(path)
def aggregate(m,folder):
    parts=[];res=[]
    for c in m['blocks']:
        with np.load(Path(folder)/f'block_{c["seed"]}.npz',allow_pickle=False)as f:
            meta=json.loads(str(f['meta']));assert meta['config']==c and meta['step']==round(c['burn']/c['h'])+round(c['sample']/c['h'])
            parts.append(np.stack([f['coarse'],f['fine']],axis=1));res.append(meta['solver_residual'])
    film=np.concatenate(parts,axis=2);n=film.shape[2];assert n==sum(c['n']for c in m['blocks'])
    V=np.array([rows(film[:,i]) for i in range(2)]);J=np.array([[rows(np.delete(film[:,i],j,axis=1))for i in range(2)]for j in range(n)])
    SE=np.sqrt((n-1)/n*np.sum((J-J.mean(0))**2,axis=0));D=J[:,1]-J[:,0];DSE=np.sqrt((n-1)/n*np.sum((D-D.mean(0))**2,axis=0))
    delta=V[1]-V[0];q=float(student.ppf(.975,n-1));radius=q*SE[1,3]+abs(delta[3])+q*DSE[3];I=[float(V[1,3]-radius),float(V[1,3]+radius)]
    return film,J,dict(scope='independent all-block g=H=0 paired-grid fixed numerical static equivalent; not continuum',manifest=m,n=n,rows=V.tolist(),jackknife_SE=SE.tolist(),paired_delta=delta.tolist(),paired_SE=DSE.tolist(),xi_L_expanded=I,xi_equivalence_pass=bool(.255<=I[0] and I[1]<=.305),max_solver_residual=np.max(res,axis=0).tolist())
def run(manifest,workers,resume=False):
    p=Path(manifest);m=json.loads(p.read_text());assert m['R'] in (3,4,5) and all(c['H']==0 for c in m['blocks'])
    folder=here/f'R{m["R"]}_passive_validation_{m["seed"]}_blocks';folder.mkdir(exist_ok=True);f=folder/'MANIFEST.json'
    if f.exists():assert resume and json.loads(f.read_text())==m
    else:assert not resume;f.write_text(json.dumps(m,indent=2)+'\n')
    with Pool(workers)as pool:pool.map(worker,[(c,str(folder),resume)for c in m['blocks']])
    film,J,out=aggregate(m,folder);path=here/f'R{m["R"]}_passive_validation_{m["seed"]}'
    path.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(path.with_suffix('.npz'),film=film,jackknife=J);print(out,flush=True)
def audit():
    S.FieldStrang=PurePassive;cfg=dict(R=3,r=1.3109702761792865,H=0.,seed=202612270849,n=3,h=.004,burn=.008,sample=.04,tag='artificial_passive_resume')
    p=here/'passive_resume_artificial.npz';a=S.advance(S.initialize(**cfg),12);z=S.advance(S.initialize(**cfg),7,p);b=S.advance(S.restore(p,cfg),12)
    assert all(np.array_equal(a[i],b[i])for i in [3,4]) and np.array_equal(np.array(a[5]),np.array(b[5]))
    p.unlink();out=dict(scope='12-step artificial pure-passive same-root resume bitwise audit',seed=cfg['seed'],exact=True);(here/'field_parallel_passive_validation_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--audit',action='store_true');p.add_argument('--manifest');p.add_argument('--workers',type=int,default=2);p.add_argument('--resume',action='store_true');a=p.parse_args()
    if a.audit:audit()
    else:run(a.manifest,a.workers,a.resume)
