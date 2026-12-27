"""Recovery of original incomplete root851 only, same independent seed, same physical protocol.
No measured window from root851 before failed implicit check. Root850 not rerun.
Original per-preimage solver retained on successful calls; deterministic residual-order repair only when strict assertion fails.
"""
from R4_passive_centered_response import *
class RobustCentered(Centered):
    def __init__(self,R,r,h):
        super().__init__(R,r,h);self.recovery=[];self.coarse_index=-1
    def repair(self,base,tol):
        # Same fixed-point equation, same residual test as final original check.
        base=np.asarray(base);Y=base.copy();pending=np.arange(len(Y));counts=np.zeros(len(Y),int)
        for i in range(128):
            if not len(pending):break
            V=self.beta*self.D(Y[pending]);E=Y[pending]-base[pending]-V
            good=np.linalg.norm(E,axis=-1)<tol
            counts[pending[good]]=i+1
            Y[pending[~good]]-=E[~good]
            pending=pending[~good]
        if len(pending):raise RuntimeError('strict repaired root failed; no tolerance relaxation')
        res=float(np.max(np.linalg.norm(Y-base-self.beta*self.D(Y),axis=-1)))
        assert res<tol
        self.maxres=max(self.maxres,res);self.it=max(self.it,int(counts.max()))
        return Y,res,int(counts.max())
    def solve(self,base,tol=None):
        tol=max(self.h**4,1e-12) if tol is None else tol
        try:return super().solve(base,tol=tol)
        except AssertionError:
            Y,res,it=self.repair(base,tol)
            self.recovery.append(dict(coarse_index=self.coarse_index,h=self.h,root_residual=res,tolerance=tol,iterations=it));return Y
def checkpoint(path,C,D,rng,X,Y,V,W,X0,samples,j,cfg,prop):
    meta=dict(cfg=cfg,j=j,rng=rng.bit_generator.state,initial_proposals=prop,root_recovery=[C.recovery,D.recovery],root_residual=[C.maxres,D.maxres],tangent_residual=[getattr(C,'tan_res',0.),getattr(D,'tan_res',0.)],iterations=[C.it,D.it])
    tmp=path.with_suffix('.tmp.npz');np.savez_compressed(tmp,meta=np.array(json.dumps(meta)),X=X,Y=Y,V=V,W=W,X0=X0,samples=np.array(samples));tmp.replace(path)
def run(resume=False):
    M=json.loads((here/'R4_passive_response_manifest.json').read_text());cfg=M['blocks'][1];assert cfg['seed']==202612270851
    h=cfg['h'];n=cfg['n'];seed=cfg['seed'];p=here/'R4_passive_centered_response_202612270851_replay';ck=p.with_name(p.name+'_checkpoint.npz');assert not (here/'R4_passive_centered_response_202612270851.npz').exists() and not p.with_suffix('.npz').exists()
    C=RobustCentered(R,r,h);D=RobustCentered(R,r,h/2);rng=np.random.default_rng(seed)
    if resume:
        with np.load(ck,allow_pickle=False)as z:
            meta=json.loads(str(z['meta']));assert meta['cfg']==cfg;rng.bit_generator.state=meta['rng'];start=meta['j'];prop=meta['initial_proposals'];C.recovery,D.recovery=meta['root_recovery'];C.maxres,D.maxres=meta['root_residual'];C.tan_res,D.tan_res=meta['tangent_residual'];C.it,D.it=meta['iterations'];X,Y,V,W,X0=[z[k].copy()for k in ['X','Y','V','W','X0']];samples=list(z['samples'])
    else:
        assert not ck.exists()
        X,prop=initial(C,cfg['initial_seed'],n);X0=X.copy();Y=X.copy();V=np.zeros((2,*X.shape),complex);W=V.copy();samples=[];start=0
    B=round(cfg['burn']/h);T=round(cfg['total']/h);stride=round(.016/h);t=time.time()
    for j in range(start,T):
        C.coarse_index=D.coarse_index=j
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);zc=(D.a*D.c*z1+D.c*z2)/C.c
        X,V=C.step_static_tangent(X,V,zc);Y,W=D.step_static_tangent(Y,W,z1);Y,W=D.step_static_tangent(Y,W,z2)
        if j+1>=B and (j+1-B)%stride==0:samples.append(np.stack([V[:,:,C.model.i0].real,W[:,:,D.model.i0].real]))
        if (j+1)%500==0 or j+1==T:
            checkpoint(ck,C,D,rng,X,Y,V,W,X0,samples,j+1,cfg,prop);print('root851 replay',j+1,T,len(C.recovery),len(D.recovery),time.time()-t,flush=True)
    a=np.array(samples);assert len(a)==376
    out=dict(scope='same planned root851 replay after original pre-observation software failure, completed root850 not repeated; no loosened solver tolerance',cfg=cfg,initial_proposals=prop,shape=list(a.shape),elapsed=time.time()-t,root_recovery=[C.recovery,D.recovery],root_residual=[C.maxres,D.maxres],tangent_residual=[C.tan_res,D.tan_res])
    p.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),samples=a,initial=X0);print(out,flush=True)
def audit():
    rng=np.random.default_rng(202612270878);C=RobustCentered(4,r,.002);X=C.initial(rng,3);base=C.a*X+C.beta*C.D(X)+C.c*realnoise(rng,len(X),C.N)
    a=C.solve(base,tol=1e-12);b,res,it=C.repair(base,1e-12)
    assert res<1e-12 and np.max(abs(a-b))<1e-10
    out=dict(scope='artificial strict original root versus deterministic fallback repair',seed=202612270878,max_difference=float(np.max(abs(a-b))),repair_residual=res,iterations=it);(here/'R4_centered_replay_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--resume',action='store_true');p.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.audit:audit()
    else:run(a.resume)
