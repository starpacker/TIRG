"""Gaussian-innovation integration by parts score control, artificial tests.
Real coordinates; Sigma is covariance of independent detector noise.
No physical trajectory or parameter acquisition.
"""
import numpy as np,json
from pathlib import Path
def lin(eta,v,Si):return np.einsum('...i,ij,...j->...',eta,Si,v)
def q(v,w,Si):return np.einsum('...i,ij,...j->...',v,Si,w)
def scores(eta,alpha,beta,w,r,Si):
    return alpha+lin(eta,w,Si), beta+lin(eta,r,Si)+.5*(lin(eta,w,Si)**2-q(w,w,Si))
def signed_moments(am,ap,bm,bp,wm,wp,rm,rp,Si):
    dw=wm-wp;sw=wm+wp;dr=rm-rp
    return (am-ap)**2+q(dw,dw,Si),(bm-bp)**2+q(dr,dr,Si)+.25*(q(dw,dw,Si)*q(sw,sw,Si)+q(dw,sw,Si)**2)
def gaussian_linear(rng):
    # X=M z. Split v between latent innovation and detector with exact optimum.
    M=np.array([[1.,.3,-.2],[.1,.8,.5],[.4,-.1,1.2]])
    v=np.array([.8,-.2,.3]);W=np.array([.1,.25,-.15]);n=20000
    out=[]
    for sigma in [1.,.01,.0001,1e-6]:
        S=sigma*np.eye(3);Si=np.linalg.inv(S);Q=M@M.T+S;Qi=np.linalg.inv(Q)
        u=M.T@Qi@v;a=M.T@Qi@W;w=v-M@u;z=rng.normal(size=(n,3));eta=rng.normal(size=(n,3))*np.sqrt(sigma);Y=z@M.T+eta
        du=z@u;da=z@a
        beta=.5*(du*du-u@u)+da
        residual=W-M@a+du[:,None]*w
        t1,t2=scores(eta,du,beta,w,residual,Si)
        exact1=Y@Qi@v;exact2=Y@Qi@W+.5*(exact1*exact1-v@Qi@v)
        err=max(np.max(abs(t1-exact1)),np.max(abs(t2-exact2)))
        assert err<2e-8
        qv=v@Si@v;qq=v@Qi@v
        raw2=W@Si@W+.5*qv*qv;true2=W@Qi@W+.5*qq*qq
        out.append(dict(detector_variance=sigma,exact_first_moment=qq,raw_first_moment=qv,exact_second_moment=true2,raw_second_moment=raw2,first_raw_to_optimal=qv/qq,second_raw_to_optimal=raw2/true2,max_error=float(err)))
    return out
def nonlinear_check(rng):
    # Scalar z; nonlinear polynomial X, V, W, u, a. Direct derivatives via
    # the exact 1D Stein identity, compared against analytical witness response.
    n=400000;z=rng.normal(size=n);eta=.5*rng.normal(size=n);Si=np.array([[4.]])
    X=z+.1*z*z;J=1+.2*z;V=.3+.1*z;W=.1*z*z
    u=.2*np.tanh(z);up=.2*(1-np.tanh(z)**2);upp=-.4*np.tanh(z)*(1-np.tanh(z)**2)
    a=.05*z;ap=.05
    alpha=z*u-up;alphap=u+z*up-upp
    w=V-J*u;wp=.1-.2*u-J*up
    beta=.5*(alpha**2-u*alphap)+z*a-ap
    r=W-.5*u*(.2*u+J*up)-u*wp+alpha*w-J*a
    t1,t2=scores(eta[:,None],alpha,beta,w[:,None],r[:,None],Si)
    Y=X+eta;f=np.tanh(Y);fp=1-f*f;fpp=-2*f*fp
    exact1=fp*V;exact2=fp*W+.5*fpp*V*V
    a1=f*t1-exact1;a2=f*t2-exact2
    zscore=[float(a1.mean()/(a1.std(ddof=1)/np.sqrt(n))),float(a2.mean()/(a2.std(ddof=1)/np.sqrt(n)))]
    assert max(map(abs,zscore))<5
    # Exact conditional Gaussian moment of a signed difference for arbitrary controls.
    m1,m2=signed_moments(alpha,-alpha,beta,-beta,w[:,None],-w[:,None],r[:,None],-r[:,None],Si)
    d1=(2*t1)**2
    # quadratic terms cancel under w→−w; not simply 2*t2.
    tt1,tt2=scores(eta[:,None],-alpha,-beta,-w[:,None],-r[:,None],Si)
    d2=(t2-tt2)**2
    zs=[float(np.mean(x-y)/(np.std(x-y,ddof=1)/np.sqrt(n))) for x,y in [(d1,m1),(d2,m2)]]
    assert max(map(abs,zs))<5
    return dict(n=n,witness_STEIN_identity_nominal_z=zscore,signed_noise_moment_nominal_z=zs)
def main():
    rng=np.random.default_rng(202612270990);out=dict(scope='synthetic Gaussian linear and nonlinear polynomial latent map controls, no physical samples',seed=202612270990,linear=gaussian_linear(rng),nonlinear=nonlinear_check(rng))
    Path('gaussian_transport_score_control_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
