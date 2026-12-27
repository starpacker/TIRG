"""Reference implementation for whole-mode common phase control.
Shape (...,frames,3) complex frozen representatives; no physical data read.
"""
import numpy as np,json
from pathlib import Path
qmap={'A':np.array([1,2,1]),'B':np.array([-1,1,1])}
kmap={'A':np.array([[1,0],[-1,-1],[1,2]]),'B':np.array([[1,0],[-1,-1],[2,1]])}
def coords(movie,camera):
    x=np.asarray(movie);assert x.shape[-1]==3 and np.iscomplexobj(x)
    theta=np.angle(x[...,0,:]);assert np.all(np.abs(x[...,0,:])>0)
    phase=np.exp(1j*theta);Z=x/phase[...,None,:];chi=np.exp(1j*np.sum(theta*qmap[camera],axis=-1))
    return Z,chi,theta
def reconstruct(Z,chi,theta12,camera):
    q=qmap[camera];a=np.angle(chi)-np.sum(theta12*q[:2],axis=-1)
    theta=np.concatenate([theta12,(a/q[2])[...,None]],axis=-1)
    return Z*np.exp(1j*theta)[...,None,:]
def scramble(movie,theta):
    """Independent common rotations per mode; same theta for all frames.
    Conjugate partners, if represented separately, must be reconstructed by conjugation."""
    return movie*np.exp(1j*theta)[...,None,:]
def audit():
    rng=np.random.default_rng(202612270837);X=rng.normal(size=(128,5,3))+1j*rng.normal(size=(128,5,3));t=rng.uniform(-np.pi,np.pi,(128,3));a=rng.uniform(-np.pi,np.pi,(128,2));rows=[]
    for camera in ('A','B'):
        Z,c,v=coords(X,camera);Y=reconstruct(Z,c,v[...,:2],camera)
        Zt,ct,_=coords(scramble(X,a@kmap[camera].T),camera)
        Zs,cs,_=coords(scramble(X,t),camera)
        Zn,cn,_=coords(-X,camera)
        errs=dict(reconstruction=float(np.max(abs(Y-X))),translation_invariant_Z=float(np.max(abs(Zt-Z))),translation_invariant_closure=float(np.max(abs(ct-c))),scramble_preserves_quotient=float(np.max(abs(Zs-Z))),sign_invariant_quotient=float(np.max(abs(Zn-Z))),sign_character=float(np.max(abs(cn-(c if camera=='A' else -c)))),commutes_reversal=float(np.max(abs(scramble(X[:,::-1],t)-scramble(X,t)[:,::-1]))))
        assert max(errs.values())<1e-12
        rows.append(dict(camera=camera,errors=errs))
    o=dict(scope='synthetic complex arrays, exact symmetry operations in floating arithmetic, no physical movies/no KL estimate',seed=202612270837,rows=rows)
    (Path(__file__).resolve().parent/'camera_phase_control_audit.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
if __name__=='__main__':audit()
