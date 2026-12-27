"""Two-sided passive tangent detector score identity; artificial audit only.
Complex circular detector noise ν=E|η|²; identical frozen observation for both
directions. This does not simulate any physical trajectory.
"""
import numpy as np,json
from pathlib import Path
def lscore(eta,v,nu):
    return 2*np.sum((eta.conj()*v).real/nu,axis=(-2,-1))
def qnorm(v,nu):
    return 2*np.sum(abs(v)**2/nu,axis=(-2,-1))
def qinner(v,w,nu):
    return 2*np.sum((v.conj()*w).real/nu,axis=(-2,-1))
def signed(eta,Vminus,Vplus,Wminus,Wplus,nu):
    a=lscore(eta,Vminus,nu);b=lscore(eta,Vplus,nu)
    d=a-b
    s2=lscore(eta,Wminus-Wplus,nu)+.5*(d*(a+b)-(qnorm(Vminus,nu)-qnorm(Vplus,nu)))
    return d,s2
def noise_moments(Vminus,Vplus,Wminus,Wplus,nu):
    dm=Vminus-Vplus;sm=Vminus+Vplus
    dq=qnorm(dm,nu);sq=qnorm(sm,nu);cross=qinner(dm,sm,nu)
    return dq,qnorm(Wminus-Wplus,nu)+.25*(dq*sq+cross*cross)
def audit():
    rng=np.random.default_rng(202612270950);nu=np.array([.001,.0007,.0004])
    V=rng.normal(size=(5,3))+1j*rng.normal(size=(5,3));U=V+.15*(rng.normal(size=V.shape)+1j*rng.normal(size=V.shape))
    W=.2*(rng.normal(size=V.shape)+1j*rng.normal(size=V.shape));Z=W+.02*(rng.normal(size=V.shape)+1j*rng.normal(size=V.shape))
    n=200000;eta=(rng.normal(size=(n,5,3))+1j*rng.normal(size=(n,5,3)))*np.sqrt(nu/2)
    x,y=signed(eta,V,U,W,Z,nu);truth=np.array(noise_moments(V,U,W,Z,nu));a=np.stack([x*x,y*y],axis=-1)
    means=a.mean(0);se=a.std(0,ddof=1)/np.sqrt(n);err=(means-truth)/se
    assert np.max(abs(err))<5
    # Exact draw-wise identical derivatives cancel, including second coefficient.
    x0,y0=signed(eta[:8],V,V,W,W,nu);assert np.max(abs(x0))==np.max(abs(y0))==0
    # Finite-difference of Gaussian likelihood ratio on arbitrary noisy samples;
    # scale derivatives to avoid an excessively ill-conditioned exponential.
    V*=.002;U*=.002;W*=.002;Z*=.002;E=eta[:8];epsilon=1e-4
    def ratio(g,v,w):
        dx=g*v+g*g*w
        return np.exp(lscore(E,dx,nu)-.5*qnorm(dx,nu))
    def diff(g):return ratio(g,V,W)-ratio(g,U,Z)
    x,y=signed(E,V,U,W,Z,nu);e1=np.max(abs((diff(epsilon)-diff(-epsilon))/(2*epsilon)-x))
    e2=np.max(abs((diff(epsilon)+diff(-epsilon))/(2*epsilon**2)-y))
    assert e1<1e-8 and e2<1e-6
    out=dict(scope='synthetic Gaussian detector arrays only; no physical samples',seed=202612270950,n=n,analytic_second_moments=truth.tolist(),MC_mean=means.tolist(),MC_SE=se.tolist(),nominal_z=err.tolist(),identical_exact_zero=True,FD_errors=[float(e1),float(e2)])
    Path('paired_detector_weak_score_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
