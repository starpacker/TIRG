"""Same paired static development bracket, parallel candidate arms sharing identical RNG root.
Independent seeds are reserved for qualification. No time arrow, no R6.
"""
from field_passive_anchor_preflight import *
from multiprocessing import Pool
def arm(cfg):
    R,r,seed,n,h,burn,sample=cfg
    rng=np.random.default_rng(seed);C=PassiveAnchor(R,r,h);X=C.initial(rng,n)
    idx=np.r_[C.model.i0,np.flatnonzero(C.model.K==9)]
    B=round(burn/h);T=B+round(sample/h);stride=max(1,round(.016/h));film=[];st=time.time()
    for j in range(T):
        z=realnoise(rng,n,C.N);X=C.solve(C.a*X+C.beta*C.D(X)+C.c*z)
        if j>=B and (j-B)%stride==0:film.append(X[:,idx].copy())
        if j%500==499:print('parallel passive arm',R,r,j+1,T,time.time()-st,flush=True)
    return np.array(film),C.maxres
def run(R,rs,seed,n=12,h=.004,burn=5.,sample=12.,workers=3):
    t=time.time();cfg=[(R,r,seed,n,h,burn,sample)for r in rs];assert R in (3,4,5)
    with Pool(workers)as p:out=p.map(arm,cfg)
    film=np.stack([a[0]for a in out],axis=1);V=np.array([rows(film[:,i])for i in range(len(rs))]);J=np.array([[rows(np.delete(film[:,i],j,axis=1))for i in range(len(rs))]for j in range(n)])
    SE=np.sqrt((n-1)/n*np.sum((J-J.mean(0))**2,axis=0))
    out=dict(scope='parallel shared-innovation g=H=0 paired candidate development; exact passive mean zero; finite burn/grid only',R=R,rs=rs,seed=seed,n=n,h=h,burn=burn,sample=sample,columns=['mean','S0','S1','xi_over_L'],rows=V.tolist(),jackknife_SE=SE.tolist(),max_residual=max(a[1]for a in out),elapsed=time.time()-t)
    (here/f'R{R}_passive_anchor_preflight_{seed}.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'R{R}_passive_anchor_preflight_{seed}.npz',film=film,jackknife=J);print(out,flush=True)
def audit():
    R=3;rs=[.85,1.45,2.05];seed=202612270838;n=2;h=.004;burn=.008;sample=.04
    cfg=[(R,r,seed,n,h,burn,sample)for r in rs];C=[PassiveAnchor(R,r,h)for r in rs];rng=np.random.default_rng(seed);X=[C[0].initial(rng,n)]*len(C);film=[]
    idx=np.r_[C[0].model.i0,np.flatnonzero(C[0].model.K==9)]
    for j in range(12):
        z=realnoise(rng,n,C[0].N);X=[c.solve(c.a*x+c.beta*c.D(x)+c.c*z)for c,x in zip(C,X)]
        if j>=2 and (j-2)%4==0:film.append(np.stack([x[:,idx]for x in X]))
    with Pool(3)as p:o=p.map(arm,cfg)
    P=np.stack([x[0]for x in o],axis=1);assert np.array_equal(P,np.array(film))
    out=dict(scope='artificial 12-step parallel arms vs paired serial bitwise replay',seed=seed,shape=list(P.shape),exact=True);(here/'field_parallel_passive_preflight_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--audit',action='store_true');p.add_argument('--R',type=int);p.add_argument('--rs',nargs='+',type=float);p.add_argument('--seed',type=int);p.add_argument('--workers',type=int,default=3);a=p.parse_args()
    if a.audit:audit()
    else:run(a.R,a.rs,a.seed,workers=a.workers)
