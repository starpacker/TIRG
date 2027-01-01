"""Deterministic testing of the complete two-reading inverse, never an M1 trajectory."""
import numpy as np
import sympy as s
from pair import estimate, statistics


def harmonic(n,mass,kappa,D,b,h,sigma,*,angle30=False,raw_only=False):
    """Gauss quadrature of the observed noisy scalars on a coupled harmonic ring.
    The inverse sees no signed angle, field, covariance or parameter.
    """
    A=np.eye(n)
    A=mass*A+kappa*(2*A-np.roll(A,1,0)-np.roll(A,-1,0))
    k,U=np.linalg.eigh(A)
    H=np.linalg.inv(A)
    var=H[0,0]+sigma**2
    tim,wt=np.polynomial.legendre.leggauss(16)
    q,v=np.polynomial.hermite_e.hermegauss(7)
    v/=np.sqrt(2*np.pi)
    angles=(np.array([-1,1])*np.pi/6 if angle30 else np.arange(16)*(2*np.pi/16))
    t,i,j,idx,a,r=np.meshgrid(np.r_[0,h*(tim+1)/2],np.arange(3),np.arange(3),
                              np.arange(len(angles)),np.arange(len(v)),np.arange(len(v)),indexing="ij")
    t,i,j,idx,a,r=[w.ravel() for w in (t,i,j,idx,a,r)]
    c=np.cos(angles[idx])
    sn=np.sin(angles[idx])
    site=np.array([0,1,n-1])
    cov=np.zeros(len(t))
    for l,eigen in enumerate(k):
        cov+=U[site[i],l]*U[site[j],l]*np.exp(-eigen*D*t)/eigen*(
            c*np.cos(eigen*b*t)+sn*np.sin(eigen*b*t))
    y=np.sqrt(var)*q[a]
    z=cov/np.sqrt(var)*q[a]+np.sqrt(var-cov**2/var)*q[r]
    wi=np.r_[1.,wt/2][np.searchsorted(np.r_[0,h*(tim+1)/2],t)]*v[a]*v[r]/(9*len(angles))
    raw=np.column_stack([t,i,j,c,y,z])
    if raw_only:
        return raw,wi
    out=estimate(raw,1,h,sigma,wi,angle30=angle30)
    target=2*(mass+2*kappa)*b*b/D
    vals=np.array(out["theta"]+[out["D"],out["b_squared_raw"],out["entropy_density_raw"]])
    assert np.allclose(vals,[mass,kappa,0,D,b*b,target],atol=1.e-9,rtol=1.e-10)
    flip=raw[:,[0,2,1,3,5,4]]
    rev=estimate(flip,1,h,sigma,wi,angle30=angle30)
    assert abs(rev['entropy_density_raw']-out['entropy_density_raw'])<1.e-9
    mask=(i==0)&(j==0)&(t>0)
    arrow=np.sum((8 if angle30 else 4)*wi[mask]*sn[mask]*y[mask]*z[mask])/wi[mask].sum()
    if b:
        assert arrow*b>0
    else:
        assert abs(arrow)<1.e-10
    print(f"ring={n} b={b:+.2f} density={out['entropy_density_raw']:.8f} target={target:.8f} signed={arrow:.8f}")
    return out,arrow


def symbolic():
    h,t,D,b=s.symbols("h t D b",real=True)
    lam=-D+s.I*b
    assert s.expand(lam**2+2*D*lam+D**2+b**2)==0
    # Arbitrary complex response jets beyond exponential single-mode decay.
    W=2+(3+s.I*b)*t+(-7-2*s.I*b)*t**2
    V=1+lam*s.integrate(W,t)
    U=4+lam*s.integrate(V,t)
    U,V,W=[s.expand(s.re(p)) for p in (U,V,W)]
    for f in ((1-t/h)**2,t/h*(1-t/h)**2):
        def integ(p):
            return s.integrate(s.expand(p),(t,0,h))
        A=-f.subs(t,0)-2*integ(s.diff(f,t)*V)
        B=integ(f*W)
        C=-s.diff(f,t).subs(t,0)*U.subs(t,0)-integ(s.diff(f,t,2)*U)
        assert s.expand(A*D+B*(D*D+b*b)-C)==0
    print("PASS: time integrations for complex non-exponential moments")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    symbolic()
    for n in (3,7):
        for b in (0.,.2,.9):
            plus,u=harmonic(n,1.1,.3,.7,b,.45,.4)
            if b:
                minus,v=harmonic(n,1.1,.3,.7,-b,.45,.4)
                assert abs(u+v)<1.e-10
                assert abs(plus['entropy_density']-minus['entropy_density'])<1.e-9
    print("PASS: noisy raw scalar pairs, static inversion, both clock rows, sign and replay reversal")
