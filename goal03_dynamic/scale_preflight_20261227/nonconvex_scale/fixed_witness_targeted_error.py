"""Target-specific first-score residual multipliers on actual passive Gibbs samples.
Empirical only, no certified population or physical KL."""
from fixed_witness_wick_resolvent import *
from passive_mehler_potential import Potential,calc_b
def raw_grad(X,p):
    out=np.zeros_like(X)
    for n in range(1,7):
        its=[(w,c)for w,c in p.items()if len(w)==n]
        for lo in range(0,len(its),256):
            a=its[lo:lo+256];ix=np.array([w for w,c in a],int);co=np.array([c for w,c in a]);vals=X[:,ix]
            for j in range(n):
                rem=[k for k in range(n)if k!=j];f=(np.prod(vals[:,:,rem],axis=-1)if rem else np.ones(vals.shape[:2],complex))*co/2
                rid=np.arange(len(X))[:,None]
                np.add.at(out,(rid,N-1-ix[:,j]),f);np.add.at(out,(rid,ix[:,j]),f.conj())
    return out
def run(seed=202612270630,n=192):
    t=time.time();rng=np.random.default_rng(seed);X,p=sample(rng,n);Q=Potential(3.5);C=RefChain(.001);W=Duhamel(C);U,CG,P=build(W);ur=raw_poly(U);pr=raw_poly(P)
    Cvec=(mref-1)*X-M.modes(M.field(X)**3)/6;u0,_=W.polygrad(X,'u');p0,g0=W.polygrad(X);p1,dc1=eval_raw(X,pr,Cvec);g1=raw_grad(X,pr);u1,_=eval_raw(X,ur)
    err=np.max(abs(dot(g1,Cvec)-dc1));assert err<1e-12
    const=float(U.get((),0.)+CG.get((),0.));ubar=u0+u1-const-dc1;g=g0+g1
    b,B,DB,Bz,F=calc_b(X);h0,dh0=Q.h0(X);h1,dh1=Q.h1(X);c=41.2;hc=h0+h1+c*Bz;bc=b+c*DB;a=b-dh0-dh1
    # target-specific error for epsilon=h-hbar, representation uses -Lψbar=ubar
    multip=dot(bc,g)-hc*ubar
    # exact product identity approximant and targeted static dual component
    term=dot(hc[:,None]*a,g);alt=hc*dot(bc,g)-.5*hc**2*ubar
    gn=np.linalg.norm(g,axis=1)
    res=dict(scope='actual passive physical Gibbs field targeted error multipliers; empirical moments only',seed=seed,n=n,proposals=p,psi_grad_RMS=float(np.mean(gn**2)**.5),psi_grad_max=float(np.max(gn)),ubar_RMS=float(np.mean(ubar**2)**.5),bc_dot_grad_RMS=float(np.mean(dot(bc,g)**2)**.5),first_error_multiplier_RMS=float(np.mean(multip*multip)**.5),h_grad_psi_RMS=float(np.mean(hc*hc*gn**2)**.5),abar_dot_grad_RMS=float(np.mean(dot(a,g)**2)**.5),term_mean=float(term.mean()),term_SE=sd(term)/np.sqrt(n),integrated_identity_mean=float(alt.mean()),integrated_identity_SE=sd(alt)/np.sqrt(n),paired_identity_residual=float(np.mean(term-alt)),paired_identity_SE=sd(term-alt)/np.sqrt(n),eps_grad_dot_check=float(err),caps=[dict(cap=k,tail_RMS=float(np.mean(np.maximum(gn-k,0)**2)**.5))for k in [1e-6,2e-6,5e-6,1e-5]],elapsed=time.time()-t)
    (here/'fixed_witness_targeted_error.json').write_text(json.dumps(res,indent=2)+'\n');print(res,flush=True)
if __name__=='__main__':run()
