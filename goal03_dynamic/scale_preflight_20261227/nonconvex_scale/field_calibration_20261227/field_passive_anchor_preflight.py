"""Static only, g=H=0 development bracket. Paired common noise; no arrow, no R6."""
from field_passive_anchor_tangent import *
def rows(x):
    # Passive symmetry: E X0=0 exactly, so no estimated centering in S0.
    s0=float(np.mean(x[...,0].real**2));s1=float(np.mean(abs(x[...,1:])**2))
    xi=np.sqrt(max(0,s0/s1-1))/(2*np.pi)
    return np.array([float(np.mean(x[...,0].real)),s0,s1,xi])
def run(R,rs,seed,n=12,h=.004,burn=5.,sample=12.):
    rng=np.random.default_rng(seed);C=[PassiveAnchor(R,float(r),h) for r in rs];X=[C[0].initial(rng,n)];X=X*len(C)
    idx=np.r_[C[0].model.i0,np.flatnonzero(C[0].model.K==9)];B=round(burn/h);T=B+round(sample/h);stride=round(.016/h);film=[];st=time.time()
    for j in range(T):
        z=realnoise(rng,n,C[0].N)
        X=[c.solve(c.a*x+c.beta*c.D(x)+c.c*z) for c,x in zip(C,X)]
        if j>=B and (j-B)%stride==0:film.append(np.stack([x[:,idx].copy() for x in X]))
        if j%500==499:print('passive static anchor',R,j+1,T,time.time()-st,flush=True)
    film=np.array(film);V=np.array([rows(film[:,i]) for i in range(len(C))])
    J=np.array([[rows(np.delete(film[:,i],j,axis=1)) for i in range(len(C))] for j in range(n)])
    SE=np.sqrt((n-1)/n*np.sum((J-J.mean(0))**2,axis=0))
    out=dict(scope='g=H=0 paired candidate development; exact passive zero mean used for S0; finite burn/grid only',
        R=R,rs=list(rs),seed=seed,n=n,h=h,burn=burn,sample=sample,columns=['mean','S0','S1','xi_over_L'],rows=V.tolist(),jackknife_SE=SE.tolist(),
        max_residual=max(c.maxres for c in C),elapsed=time.time()-st)
    (here/f'R{R}_passive_anchor_preflight_{seed}.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'R{R}_passive_anchor_preflight_{seed}.npz',film=film,jackknife=J)
    print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--R',type=int,required=True);p.add_argument('--rs',nargs='+',type=float,required=True);p.add_argument('--seed',type=int,required=True);p.add_argument('--n',type=int,default=12);a=p.parse_args();assert a.R in (3,4,5);run(a.R,a.rs,a.seed,a.n)
