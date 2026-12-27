"""Independent fixed Gaussian proposal importance diagnostic of passive static Gibbs.
Reuses all proposals, not a substitute for existing independent equivalence gate.
No active data or arrows. Exact estimator ratio in ideal law; finite sample/float only.
"""
from passive_gibbs_rejection import *
def run(R,r,m,seed,n=131072,batch=32):
    M=FieldModel(R,[(r,0.)],1);rng=np.random.default_rng(seed);rows=[];st=time.time()
    for j in range(0,n,batch):
        X=realnoise(rng,min(batch,n-j),M.N)/np.sqrt(M.K+m)
        w=np.exp(weight(M,X,r,m));z=X[:,M.i0].real
        S0=z*z;S1=np.mean(abs(X[:,M.K==9])**2,axis=1)
        rows.append(np.c_[w,w*S0,w*S1,w*z])
        if j%(batch*1024)==0:print('passive importance',R,j,n,time.time()-st,flush=True)
    A=np.concatenate(rows);assert len(A)==n
    def calc(a):
        w,x,y,z=a.mean(0);ratio=x/y;assert ratio>1
        return np.array([z/w,x/w,y/w,np.sqrt(ratio-1)/(2*np.pi)])
    est=calc(A);groups=32;B=A.reshape(groups,n//groups,4).mean(1)
    J=np.array([calc(np.delete(B,i,axis=0)) for i in range(groups)])
    se=np.sqrt((groups-1)/groups*np.sum((J-J.mean(0))**2,axis=0))
    ESS=float(A[:,0].sum()**2/np.sum(A[:,0]**2))
    out=dict(scope='fixed independent importance-proposal diagnostic; nominal group jackknife, not rigorous nonasymptotic or equivalence PASS',
         R=R,r=r,m=m,seed=seed,n=n,groups=groups,estimate=est.tolist(),jackknife_SE=se.tolist(),proposal_acceptance_equiv=float(A[:,0].mean()),ESS=ESS,max_weight=float(A[:,0].max()),elapsed=time.time()-st)
    p=here/f'R{R}_passive_importance_{seed}';p.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),rows=A);print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--R',type=int);p.add_argument('--r',type=float);p.add_argument('--m',type=float);p.add_argument('--seed',type=int);a=p.parse_args();assert a.R in (3,4,5);run(a.R,a.r,a.m,a.seed)
