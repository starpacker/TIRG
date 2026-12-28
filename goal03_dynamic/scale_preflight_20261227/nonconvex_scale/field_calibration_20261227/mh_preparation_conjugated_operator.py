"""Exact finite-state verification of prepared-density conjugated kernel identity.
Actual MH uses Gaussian lognormalizer epsilon²*s/2; this independent toy uses exact logcosh."""
from mh_augmented_direction_covariance import *
def toy():
    N=len(XS);chi=.14*XS+.07*XS**3;amps=np.array([amp(i)for i in range(N)])
    K=np.zeros((N,N));B=K.copy();C=K.copy();R=K.copy();R2=K.copy();A=K.copy()
    for i in range(N):
        for j,d,acc,pr,t,s in events(i):
            K[i,j]+=pr;B[i,j]+=pr*t;C[i,j]+=pr*(t*t-amps[i]**2)
            if acc:
                tr,_=revscore(i,j,d,acc)
                r=t-tr-(chi[j]-chi[i]);R[i,j]+=pr*r;R2[i,j]+=pr*(-2*t*r+r*r);A[i,j]+=pr*r*r
    def adj(K):return (K.T*gibbs[None,:])/gibbs[:,None]
    assert np.max(abs(adj(K)-K))<1e-14
    assert np.max(abs(adj(B)+K*chi[None,:]-chi[:,None]*K-(B-R)))<1e-14
    errs=[]
    for ep in (-1.2,-.37,.1,.73,1.4):
        Z=np.log(np.cosh(ep*amps));v=ep*chi+Z
        P=np.zeros_like(K);D=P.copy()
        for i in range(N):
            for j,d,acc,pr,t,s in events(i):
                p=pr*np.exp(ep*t-Z[i]);P[i,j]+=p
                if acc:
                    tr,_=revscore(i,j,d,acc);r=t-tr-(chi[j]-chi[i]);D[i,j]+=p*np.expm1(-ep*r)
        M=adj(P)*np.exp(v[None,:]-v[:,None]);err=np.max(abs(M-P-D));errs.append(err)
        assert err<1e-14
        d=np.exp(-v);h=np.ones(N)
        for _ in range(48):d=M@d;h=adj(P)@h
        assert np.max(abs(d*np.exp(v)-h))<1e-12
    # weak conjugated recurrences compared against exact differentiated original prep.
    hh=np.zeros(N);gg=hh.copy();kk=-chi;ll=chi*chi-amps*amps
    def sd(e,n):
        P=np.zeros_like(K);Z=np.log(np.cosh(e*amps));v=e*chi+Z
        for i in range(N):
            for j,d,acc,pr,t,s in events(i):P[i,j]+=pr*np.exp(e*t-Z[i])
        h=np.linalg.matrix_power(adj(P),n)@np.ones(N)
        return h*np.exp(-v)
    hh_err=[];gg_err=[]
    for n in range(1,49):
        gg=K@gg+2*adj(B)@hh+adj(C)@np.ones(N);hh=K@hh+adj(B)@np.ones(N)
        ll=K@ll+2*(B-R)@kk-R2@(-np.ones(N));kk=K@kk-R@np.ones(N)
        hh_err.append(np.max(abs(kk-(hh-chi))));gg_err.append(np.max(abs(ll-(gg-2*chi*hh+chi*chi-amps*amps))))
    assert max(hh_err)<1e-12 and max(gg_err)<1e-12
    e=1e-4;mid=sd(0,48);pp=sd(e,48);mm=sd(-e,48)
    assert np.max(abs((pp-mm)/(2*e)-kk))<1e-6
    assert np.max(abs((pp+mm-2*mid)/e**2-ll))<1e-5
    # Exactly check dependence on the initial density: finite-drive equilibrium-like weight
    # is not assumed to be stationary when residual circulation is nonzero.
    return dict(scope='finite ring exact matrix toy, independent from actual physical original MH',
                first_conjugation_error=float(max(hh_err)),second_conjugation_error=float(max(gg_err)),
                finite_conjugation_error=float(max(errs)),first_fd_error=float(np.max(abs((pp-mm)/(2*e)-kk))),second_fd_error=float(np.max(abs((pp+mm-2*mid)/e**2-ll))))
out=toy();(HERE/'MH_PREPARATION_CONJUGATED_OPERATOR_CHECK.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
