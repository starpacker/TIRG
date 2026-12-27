"""Pointwise charge-constrained dual residual norm, algebra only.
No physical data acquisition. Scalar r and flux F are complex charge amplitudes.
"""
import numpy as np

def local_cost(r,fluxnorm,tflux,Gamma,p,lam,D=1.):
    """Broadcast r (...,), squared flux norm (...,), T^*F (...,3),
    Gamma (...,3,3), and real charge vector p. All Hilbert metrics real.
    Returns unprojected cost and optimal projected cost (not clipped).
    """
    M=Gamma/D+np.outer(p,p)/lam
    b=-1j*np.asarray(r)[...,None]*p/lam+np.asarray(tflux)/D
    q=np.linalg.solve(M,b[...,None])[...,0]
    base=abs(r)**2/lam+fluxnorm/D
    ded=np.einsum('...i,...i->...',b.conj(),q).real
    return base,base-ded,q

def test():
    rng=np.random.default_rng(20261227)
    errs=[];cross=[];charge=[]
    for _ in range(200):
        T=rng.normal(size=(12,3));G=T.T@T;p=np.array([1.,0.,0.])
        r=rng.normal()+1j*rng.normal();F=rng.normal(size=12)+1j*rng.normal(size=12)
        lam=np.exp(rng.normal());D=np.exp(rng.normal())
        b,c,q=local_cost(r,np.vdot(F,F).real,T.T@F,G,p,lam,D)
        direct=abs(r-1j*p@q)**2/lam+np.vdot(F-T@q,F-T@q).real/D
        B=np.vstack([1j*p[None,:]/np.sqrt(lam),T/np.sqrt(D)])
        z=np.concatenate([[r/np.sqrt(lam)],F/np.sqrt(D)])
        lst=np.linalg.lstsq(B,-z,rcond=None)[0]
        err=np.linalg.norm(z+B@lst)**2
        errs.append(max(abs(c-direct),abs(c-err)))
        c0=local_cost(r,0.,np.zeros(3),G,p,lam,D)[1]
        exact=abs(r)**2/(lam+D*p@np.linalg.solve(G,p));charge.append(abs(c0-exact))
        cf=local_cost(0j,np.vdot(F,F).real,T.T@F,G,p,lam,D)[1]
        cross.append(c-c0-cf)
        assert c>=-1e-10 and c<=b+1e-10
    assert max(errs)<1e-8 and max(charge)<1e-8
    # Exact cancellation example: F=-T c, r=-i p·c.
    T=rng.normal(size=(12,3));c=np.array([1j,.2,-.7j]);p=np.array([1.,0.,0.])
    r=-1j*p@c;F=-T@c
    b,k,_=local_cost(r,np.vdot(F,F).real,T.T@F,T.T@T,p,1.,1.)
    assert abs(k)<1e-10 and b>0
    print(dict(max_minimization_error=max(errs),max_scalar_identity_error=max(charge),signed_cross_min=min(cross),signed_cross_max=max(cross),exact_cancellation_unprojected=b,exact_cancellation_projected=k))
if __name__=='__main__':test()
