"""Independent paired-grid passive static mass validation; no arrow or R6.
Tolerances inherited from predeclared active static matching, with exact zero passive mean.
"""
from field_passive_anchor_preflight import *
from scipy.stats import t as student
def run(R,r,seed,n=24,h=.004,burn=8.,sample=20.):
    rng=np.random.default_rng(seed);C=PassiveAnchor(R,r,h);F=PassiveAnchor(R,r,h/2)
    X=C.initial(rng,n);Y=X.copy();idx=np.r_[C.model.i0,np.flatnonzero(C.model.K==9)]
    B=round(burn/h);T=B+round(sample/h);stride=round(.016/h);film=[];st=time.time()
    for j in range(T):
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);zc=(F.a*F.c*z1+F.c*z2)/C.c
        X=C.solve(C.a*X+C.beta*C.D(X)+C.c*zc)
        Y=F.solve(F.a*Y+F.beta*F.D(Y)+F.c*z1)
        Y=F.solve(F.a*Y+F.beta*F.D(Y)+F.c*z2)
        if j>=B and (j-B)%stride==0:film.append(np.stack([X[:,idx],Y[:,idx]]))
        if j%500==499:print('passive static independent validation',R,j+1,T,time.time()-st,flush=True)
    film=np.array(film);V=np.array([rows(film[:,i]) for i in range(2)])
    J=np.array([[rows(np.delete(film[:,i],j,axis=1)) for i in range(2)] for j in range(n)])
    SE=np.sqrt((n-1)/n*np.sum((J-J.mean(0))**2,axis=0))
    D=J[:,1]-J[:,0];DSE=np.sqrt((n-1)/n*np.sum((D-D.mean(0))**2,axis=0))
    delta=V[1]-V[0];q=float(student.ppf(.975,n-1));radius=q*SE[1,3]+abs(delta[3])+q*DSE[3]
    I=[float(V[1,3]-radius),float(V[1,3]+radius)]
    out=dict(scope='independent g=H=0 paired fine-grid static equivalence, finite burn/grid not continuum',R=R,r=r,seed=seed,n=n,h=[h,h/2],burn=burn,sample=sample,rows=V.tolist(),jackknife_SE=SE.tolist(),paired_delta=delta.tolist(),paired_SE=DSE.tolist(),xi_L_expanded=I,xi_equivalence_pass=bool(.255<=I[0] and I[1]<=.305),zero_passive_mean_exact_by_symmetry=True,solver_residual=[C.maxres,F.maxres],elapsed=time.time()-st)
    (here/f'R{R}_passive_anchor_validation_{seed}.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'R{R}_passive_anchor_validation_{seed}.npz',film=film,jackknife=J)
    print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--R',type=int,required=True);p.add_argument('--r',type=float,required=True);p.add_argument('--seed',type=int,required=True);p.add_argument('--n',type=int,default=24);a=p.parse_args();assert a.R in (3,4,5);run(a.R,a.r,a.seed,a.n)
