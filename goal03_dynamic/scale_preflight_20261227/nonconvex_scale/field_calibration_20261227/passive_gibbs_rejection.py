"""Independent passive static Gibbs rejection; g=H=0 only.
Analytic ideal-arithmetic envelope, floating FFT/rejection as numerical implementation.
Screen proposal efficiency only, no time arrow and no R6.
"""
from field_static_preflight import *
from scipy.special import logsumexp
def envelope(R,r,m):
    return 1.5*max(m-r,0.)**2/(R/3)
def weight(M,X,r,m):
    f=M.field(X);n2=np.sum(abs(X)**2,axis=1)
    quartic=np.mean(f**4,axis=(-3,-2,-1))
    # Fourier lattice quadrature is exact on degree-four trigonometric polynomials
    # because P>4R; Parseval agrees up to floating arithmetic.
    assert np.max(abs(np.mean(f*f,axis=(-3,-2,-1))-n2))<1e-10
    assert np.max(n2*n2-quartic)<1e-9
    z=(m-r)*n2/2-M.u*quartic/24-envelope(M.R,r,m)
    assert np.max(z)<=1e-10
    return np.minimum(z,0)
def screen(R,r,seed,n=512):
    M=FieldModel(R,[(r,0.)],1);rng=np.random.default_rng(seed);masses=sorted(set([max(.1,r),.5,1.,1.5,2.,2.5,3.,3.5,4.]))
    rows=[]
    for m in masses:
        if m<=0:continue
        w=np.concatenate([weight(M,realnoise(rng,min(32,n-j),M.N)/np.sqrt(M.K+m),r,m)for j in range(0,n,32)])
        E=float(np.exp(logsumexp(w)-np.log(n)))
        rows.append(dict(m=m,log_envelope=envelope(R,r,m),acceptance_estimate=E,SE=float(np.std(np.exp(w),ddof=1)/np.sqrt(n)),max_log_accept=float(w.max())))
    return dict(R=R,r=r,seed=seed,n=n,rows=rows,best=max(rows,key=lambda a:a['acceptance_estimate']))
def iid(R,r,m,seed,n=1000,batch=32,max_proposals=200000):
    M=FieldModel(R,[(r,0.)],1);rng=np.random.default_rng(seed);accepted=[];total=0;st=time.time()
    while sum(map(len,accepted))<n and total<max_proposals:
        b=min(batch,max_proposals-total);X=realnoise(rng,b,M.N)/np.sqrt(M.K+m);w=weight(M,X,r,m);ok=np.log(rng.random(b))<w;accepted.append(X[ok]);total+=b
    X=np.concatenate(accepted)[:n];complete=len(X)==n
    meta=dict(scope='passive Gibbs independent rejection draws; ideal-law analytic envelope, floating implementation; no arrows',R=R,r=r,m=m,seed=seed,n_requested=n,n=len(X),complete=complete,proposals=total,log_envelope=envelope(R,r,m),elapsed=time.time()-st)
    if complete:
        z=X[:,M.i0].real;s0=np.mean(z*z);s1=np.mean(abs(X[:,M.K==9])**2)
        v=np.c_[z*z,np.mean(abs(X[:,M.K==9])**2,axis=1)];cov=np.cov(v,rowvar=False)/n
        xi=np.sqrt(max(0,s0/s1-1))/(2*np.pi);jac=np.array([1/s1,-s0/s1**2])/(4*np.pi*np.sqrt(s0/s1-1))
        meta.update(mean=float(z.mean()),S0=float(s0),S1=float(s1),xi_over_L=float(xi),delta_SE=float(np.sqrt(jac@cov@jac)))
    p=here/f'R{R}_passive_iid_{seed}';p.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),X=X)
    print(meta,flush=True);return meta
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--screen',action='store_true');p.add_argument('--R',type=int);p.add_argument('--r',type=float);p.add_argument('--m',type=float);p.add_argument('--seed',type=int);p.add_argument('--n',type=int,default=1000);a=p.parse_args()
    if a.screen:
        data=dict(scope='passive numerical rejection proposal efficiency only; no static parameter selection or arrows',rows=[screen(R,r,202612270810+R)for R,r in [(3,1.3109702761792865),(4,-.0783919686473071),(5,-1.9815948315247183)]])
        (here/'passive_gibbs_rejection_screen.json').write_text(json.dumps(data,indent=2)+'\n');print(data,flush=True)
    else:assert a.R in (3,4,5);iid(a.R,a.r,a.m,a.seed,a.n)
