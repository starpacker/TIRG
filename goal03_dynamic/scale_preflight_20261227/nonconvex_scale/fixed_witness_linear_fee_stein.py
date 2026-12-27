"""Targeted first stationary-score fee via exact OU inverse and passive Hodge residual.
Static original passive Gibbs; full physical conditional response difference unpriced."""
from fixed_witness_static_stein import *
def run(seed=202612270635,n=192):
    rng=np.random.default_rng(seed);X,p=sample(rng,n);W=Duhamel(RefChain(.001));A=build_active(W);M0=defaultdict(float,A)
    for d in W.terms:
        wd=tuple(sorted(map(int,d['ix'][0])));coef=d['c4']/rate(wd)
        for v,z in Bact(wd):M0[v]+=coef*z
    # odd polynomial, exact mean zero
    assert all(len(w)%2==1 for w in M0)
    raw=raw_poly(M0);chi=raw_poly(inv(M0));mval,_=eval_raw(X,raw);cv=Cvec_local(X)
    _,res=eval_raw(X,chi,cv);grad=raw_grad(X,chi)
    Q=Potential(3.5);R1=-Q.F1C_jacobi(X);cor=dot(R1,grad)
    # include fixed ψ1 contribution but not conditional physical-minus-OU u1g.
    U,CG,P=build(W);_,d0=W.polygrad(X);g1=raw_grad(X,raw_poly(P));b,B,DB,Bz,F=calc_b(X);om=dot(b+c*DB,g1)
    # independent direct multiplier evaluation
    v1,_=eval_raw(X,raw_poly(A));err=np.max(abs(mval-(dot(b+c*DB,d0)+v1)));assert err<1e-12
    out=dict(scope='actual passive Gibbs static targeted linear fee, exact OU Wick inverse and physical Hodge R1; full true conditional response unpriced',seed=seed,n=n,proposals=p,M0_RMS=float(np.mean(mval*mval)**.5),Cgrad_chi_RMS=float(np.mean(res*res)**.5),M0_plus_psi1_residual_RMS=float(np.mean((res+om)**2)**.5),omitted_psi1_RMS=float(np.mean(om*om)**.5),correction_mean=float(cor.mean()),correction_SE=float(sd(cor)/np.sqrt(n)),correction_RMS=float(np.mean(cor*cor)**.5),independent_multiplier_error=float(err))
    (here/'fixed_witness_linear_fee_stein.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
