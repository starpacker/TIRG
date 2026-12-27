"""Static physical Gibbs expectation with exact OU-Poisson integration by parts.
Frozen coefficients and independent Gibbs fields; diagnostic only."""
from fixed_witness_ou_second_operator import *
from fixed_witness_targeted_error import raw_grad
from passive_second_mehler import SecondLead
from passive_mehler_potential import calc_b
from fixed_witness_stationary_response import static_scores
def inv(wick):return {w:v/rate(w) for w,v in wick.items()if w}
def run(seed=202612270634,n=384):
    import time
    t=time.time();rng=np.random.default_rng(seed);X,p=sample(rng,n);W=Duhamel(RefChain(.001));P=build2(W);U,CG,psi1=build(W)
    raw0=[raw_poly(r)for r in P];praw=raw_poly(psi1);uraw=raw_poly(U)
    chr=raw_poly(inv(P[1]));xir=raw_poly(inv(P[2]));const2=float(P[2].get((),0.));constp=float(U.get((),0.)+CG.get((),0.))
    # Frozen centering constant from prior independent physical movie seed631, not new static sample.
    oldX,_=sample(np.random.default_rng(202612270631),128);old=np.load(here/'fixed_witness_stationary_response_202612270631.npz')
    offset=float(np.mean(old['ell']-(41.2**2)*np.sum(abs(oldX)**2,axis=1)/4+old['hbar']**2/2))
    S=SecondLead(3.5,41.2);fit=np.array(json.loads((here/'passive_second_residual_fit.json').read_text())['rows'][0]['coeff'])
    out=[]
    for j,x in enumerate(np.array_split(X,(n+31)//32)):
        b,B,DB,Bz,F=calc_b(x);h0,d0=S.h0(x);h1,d1=S.h1(x);hc=h0+h1+c*Bz;gc=d0+d1+c*DB
        ell,de,_=S.eval(x,S.C(x));_,_,odd,even=features(x);e2,de2,_=apply(even,fit);ell+=e2;de+=de2
        kc=ell-.25*c*c*np.sum(abs(x)**2,axis=1)+.5*hc*hc-offset;gk=de-.5*c*c*x+hc[:,None]*gc
        Cv=Cvec_local(x)
        u0,g0=W.polygrad(x,'u');_,pg=W.polygrad(x);u1,_=eval_raw(x,uraw);p1,cp1=eval_raw(x,praw,Cv);gp=pg+raw_grad(x,praw)
        v1,_=eval_raw(x,raw0[1]);v2,_=eval_raw(x,raw0[2]);gchi=raw_grad(x,chr);_,cxi=eval_raw(x,xir,Cv)
        orig=np.c_[kc*(u0+u1),hc*v1,v2]
        ctrl=np.c_[dot(gk,gp)+kc*(constp+cp1),dot(gc,gchi)+hc*dot(Cv,gchi),const2+cxi]
        out.append(np.c_[orig,ctrl,2*orig.sum(1),2*ctrl.sum(1)])
        if j%4==3:print('batch',j+1,time.time()-t,flush=True)
    A=np.concatenate(out);d=A[:,7]-A[:,6]
    names=['raw_k','raw_h','raw_second','stein_k','stein_h','stein_second','raw_total','stein_total']
    res=dict(scope='static actual physical passive Gibbs expectation, exact integration-by-parts identities, floating approximate h/ell and empirical errors; no true weak coefficient',seed=seed,n=n,proposals=p,independent_center_offset=offset,OU_second_mean=const2,terms=[dict(name=name,mean=float(v.mean()),SE=float(sd(v)/np.sqrt(n)),RMS=float(np.mean(v*v)**.5))for name,v in zip(names,A.T)],paired_delta=float(d.mean()),paired_delta_SE=float(sd(d)/np.sqrt(n)),elapsed=time.time()-t)
    (here/'fixed_witness_static_stein.json').write_text(json.dumps(res,indent=2)+'\n');np.savez_compressed(here/f'fixed_witness_static_stein_{seed}.npz',rows=A);print(res,flush=True)
def Cvec_local(X):return (mref-1)*X-M.modes(M.field(X)**3)/6
if __name__=='__main__':run()
