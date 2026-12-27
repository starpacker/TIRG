"""Frozen independent-block stationary Ward lag audit.
No pooling old roots, no parameter estimation, no arrow. All blocks must complete.
"""
from field_invariant_ward import *
from multiprocessing import Pool
STAT_NAMES=['mean_z','mean_norm','xi_over_L','S0','S1','centered_skew','Ward_H_eff','Ward_H_phys','self_energy0_centered','self_energy1','Ward_Lz','Ward_Lz2_half','Ward_Lshell2_half']
def stat(A,R,r):
    a=A.mean(0);n=len(A);mu=a[0];s0=a[1]-(A[:,0].sum()**2-np.sum(A[:,0]**2))/(n*(n-1));s1=a[2];kap=R/3
    Hward=r*mu+kap*a[6]/6-.02*kap**-.5*a[5]
    return np.array([mu,mu/np.sqrt(max(s0,1e-12)),np.sqrt(max(0,s0/s1-1))/(2*np.pi),s0,s1,(a[3]-3*mu*a[1]+2*mu**3)/max(s0,1e-12)**1.5,Hward,Hward/kap**2.5,1/s0-r,1/s1-9-r,*a[-3:]])
def summary(A,R,r):
    a=stat(A,R,r);n=len(A);jj=np.array([stat(np.delete(A,j,axis=0),R,r)for j in range(n)])
    se=np.sqrt((n-1)/n*np.sum((jj-jj.mean(0))**2,axis=0));return a,se
def worker(cfg):
    path=here/f'R{cfg["R"]}_ward_lag_{cfg["seed"]}.json';raw=path.with_suffix('.npz')
    assert not path.exists() and not raw.exists(),'repeated root forbidden'
    run(**cfg)
    return str(path)
def parallel(manifest,workers):
    man=json.loads(Path(manifest).read_text());cfg=man['blocks'];n=sum(c['n'] for c in cfg);R=man['R'];r=man['r']
    assert len({c['seed']for c in cfg})==len(cfg) and all(c['R']==R and c['r']==r and c['H']==man['H'] and c['h']==man['h'] for c in cfg)
    with Pool(workers) as p:paths=p.map(worker,cfg)
    A=[];base=[];corr=[];tau=[];d=[]
    for c,path in zip(cfg,paths):
        path=Path(path);z=json.loads(path.read_text());assert z['complete'] and z['met']==c['n']
        with np.load(path.with_suffix('.npz'))as f:A.append(f['A']);base.append(f['base']);corr.append(f['corr']);tau.append(f['tau'])
        d.append(z)
    A=np.concatenate(A);base=np.concatenate(base);corr=np.concatenate(corr);tau=np.concatenate(tau);assert len(A)==n and np.all(tau>0)
    a,se=summary(A,R,r)
    out=dict(scope='new independent fixed-step stationary Ward lag audit; union of predeclared independent seed blocks only; no old-root pooling',manifest=man,complete=True,met=n,n=n,stat_names=STAT_NAMES,stats=a.tolist(),jackknife_SE=se.tolist(),base=base.mean(0).tolist(),correction=corr.mean(0).tolist(),max_meeting_time=float(tau.max()*man['lag']),max_solver_residual=max(z['residual']for z in d))
    p=Path(manifest).with_name(Path(manifest).stem+'_result');p.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),A=A,base=base,corr=corr,tau=tau);print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('manifest');p.add_argument('--workers',type=int,default=2);a=p.parse_args();parallel(a.manifest,a.workers)
