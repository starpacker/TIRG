"""Bit-preserving checkpoints for the existing paired static validation protocol.
Future roots only. Restoring a checkpoint is not a new acquisition or parameter revision."""
from field_strang_validation import *
def initialize(R,r,H,seed,n,h,burn,sample,tag):
 C=FieldStrang(R,r,H,h);F=FieldStrang(R,r,H,h/2);rng=np.random.default_rng(seed);X=C.initial(rng,n);Y=X.copy()
 cfg=dict(R=R,r=r,H=H,seed=seed,n=n,h=h,burn=burn,sample=sample,tag=tag)
 return C,F,rng,X,Y,[[],[]],0,cfg
def checkpoint(path,C,F,rng,X,Y,out,j,cfg):
 meta=dict(config=cfg,step=j,rng=rng.bit_generator.state,solver_residual=[C.maxres,F.maxres],iterations=[C.it,F.it],scope='resume same frozen seed/parameter/grid only')
 tmp=path.with_suffix('.tmp.npz')
 np.savez_compressed(tmp,meta=np.array(json.dumps(meta)),X=X,Y=Y,coarse=np.array(out[0]),fine=np.array(out[1]))
 tmp.replace(path)
def restore(path,expected):
 with np.load(path,allow_pickle=False)as f:
    m=json.loads(str(f['meta']));assert m['config']==expected,'cannot resume with different frozen protocol'
    C=FieldStrang(expected['R'],expected['r'],expected['H'],expected['h']);F=FieldStrang(expected['R'],expected['r'],expected['H'],expected['h']/2)
    rng=np.random.default_rng(expected['seed']);rng.bit_generator.state=m['rng'];C.maxres,F.maxres=m['solver_residual'];C.it,F.it=m['iterations']
    return C,F,rng,f['X'].copy(),f['Y'].copy(),[list(f['coarse']),list(f['fine'])],int(m['step']),m['config']
def advance(S,finish,ck=None,interval=500):
 C,F,rng,X,Y,out,start,cfg=S;h=cfg['h'];B=round(cfg['burn']/h);total=B+round(cfg['sample']/h);stride=max(1,round(.016/h));idx=np.r_[C.model.i0,np.flatnonzero(C.model.K==9)];assert start<=finish<=total
 for j in range(start,finish):
    z1=realnoise(rng,len(X),C.N);z2=realnoise(rng,len(X),C.N);zc=(F.a*F.c*z1+F.c*z2)/C.c
    X=C.step_noise(X,zc);Y=F.step_noise(F.step_noise(Y,z1),z2)
    if j>=B and (j-B)%stride==0:
       for k,Z in enumerate([X,Y]):out[k].append(Z[:,idx].copy())
    if ck is not None and ((j+1)%interval==0 or j+1==finish):
       checkpoint(ck,C,F,rng,X,Y,out,j+1,cfg);print('checkpoint',cfg['R'],cfg['tag'],j+1,total,flush=True)
 return C,F,rng,X,Y,out,finish,cfg
def summarize(S,elapsed):
 C,F,rng,X,Y,out,j,cfg=S;h=cfg['h'];n=cfg['n'];stride=max(1,round(.016/h));assert j==round(cfg['burn']/h)+round(cfg['sample']/h)
 films=np.array(out);rows=[report(f[:,None],h*stride)[0]for f in films];ds=[]
 for k in range(n):
    v=[]
    for lev in range(2):
       Z=np.delete(films[lev],k,axis=1);u=Z[...,0].real.mean();s0=np.mean((Z[...,0].real-u)**2);s1=np.mean(abs(Z[...,1:])**2);v.append([u/np.sqrt(s0),np.sqrt(max(0,s0/s1-1))/(2*np.pi)])
    ds.append(np.array(v[1])-v[0])
 ds=np.array(ds);delta=np.array([rows[1]['mean_norm']-rows[0]['mean_norm'],rows[1]['xi_over_L']-rows[0]['xi_over_L']]);R=cfg['R'];tag=cfg['tag'];seed=cfg['seed']
 result=dict(scope='independent conjugate field development finite burn and paired step numerical validation, resumable same frozen kernel, no continuum certificate',**{k:v for k,v in cfg.items()if k not in ['h','tag']},h=[h,h/2],physical_r=cfg['r']/(R/3)**2,physical_H=cfg['H']/(R/3)**2.5,rows=rows,paired_delta=delta.tolist(),paired_jackknife_SE=np.sqrt((n-1)/n*np.sum((ds-ds.mean(0))**2,axis=0)).tolist(),solver_residual=[C.maxres,F.maxres],elapsed=elapsed)
 (here/f'R{R}_{tag}.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(here/f'R{R}_{tag}_{seed}.npz',films=films);print(result,flush=True)
def run(R,r,H,seed,n=24,h=.004,burn=8.,sample=20.,tag='validate',resume=False):
 t=time.time();S=initialize(R,r,H,seed,n,h,burn,sample,tag);cfg=S[-1];p=here/f'R{R}_{tag}_{seed}_checkpoint.npz'
 if resume:S=restore(p,cfg)
 elif p.exists():raise RuntimeError('checkpoint exists; explicitly resume existing root rather than repeat')
 S=advance(S,round(burn/h)+round(sample/h),p);summarize(S,time.time()-t)
def audit():
 p=here/'field_resume_artificial_audit.npz';a=initialize(3,1.45,-2.30,202612270792,3,.004,.008,.04,'artificial_resume');b=initialize(3,1.45,-2.30,202612270792,3,.004,.008,.04,'artificial_resume')
 full=advance(a,12);cut=advance(b,7,p);res=advance(restore(p,cut[-1]),12)
 for k in [3,4]:assert np.array_equal(full[k],res[k])
 assert np.array_equal(np.array(full[5]),np.array(res[5]))and full[2].bit_generator.state==res[2].bit_generator.state
 out=dict(scope='artificial 12-step uninterrupted versus 7+resume+5 bitwise audit; no physical validation',bitwise_X_Y=True,bitwise_films=True,bitwise_RNG_state=True,solver_residual_equal=[full[0].maxres==res[0].maxres,full[1].maxres==res[1].maxres])
 p.unlink();(here/'field_strang_resumable_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--audit',action='store_true');p.add_argument('--R',type=int);p.add_argument('--r',type=float);p.add_argument('--H',type=float);p.add_argument('--seed',type=int);p.add_argument('--n',type=int,default=24);p.add_argument('--tag',default='validate');p.add_argument('--resume',action='store_true');a=p.parse_args()
 if a.audit:audit()
 else:run(a.R,a.r,a.H,a.seed,a.n,tag=a.tag,resume=a.resume)
