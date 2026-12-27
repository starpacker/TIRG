"""Prospective one-per-camera bounded closure witness; no physical data.
Fixed positive normalizers independent of arrow (original detector shell variances).
"""
import numpy as np,json
from pathlib import Path
from camera_phase_control import qmap,coords,scramble
# Fixed reference SNR coarse-scale static R3 moments (round numerical constants saved before arrow).
# Use original field-plus-noise scale, one per frozen shell, unchanged across scales.
SIGMA=np.sqrt(np.array([.08324367493713677+.0007476619160650642,
                        .04741471918820516+.00043839161449976796,
                        .020772435198714915+.0002236587457687685]))
def bounded(z):
    x=z/SIGMA
    return x/np.sqrt(1+abs(x)**2)
def witness(X,camera):
    x=bounded(np.asarray(X));assert x.shape[-2:]==(5,3)
    def a(z):
        if camera=='A':return (z[...,0,0]*z[...,1,1]*z[...,3,1]*z[...,4,2]).real
        if camera=='B':return (z[...,0,0].conj()*z[...,2,1]*z[...,4,2]).real
        raise ValueError(camera)
    return (a(x)-a(x[...,::-1,:]))/2
def audit():
    rng=np.random.default_rng(202612270876);x=rng.normal(size=(128,5,3))+1j*rng.normal(size=(128,5,3));rows=[]
    from camera_phase_control import kmap
    u=rng.uniform(-np.pi,np.pi,(128,2))
    for cam in ['A','B']:
        f=witness(x,cam);rz=witness(x[:,::-1],cam);s=witness(-x,cam);tr=witness(scramble(x,u@kmap[cam].T),cam)
        # one primitive closure character only; exact 3 rotations extract zero EVEN THOUGH
        # non-polynomial, due independently neutral denominator (not a generic clipping identity).
        a=sum(witness(scramble(x,np.array([0,0,2*np.pi*k/3])),cam)for k in range(3))/3
        errs=dict(time_odd=float(np.max(abs(f+rz))),sign_parity=float(np.max(abs(s-(f if cam=='A' else -f)))),translation=float(np.max(abs(f-tr))),specific_neutral_projection=float(np.max(abs(a))),max_abs=float(np.max(abs(f))))
        assert max(v for k,v in errs.items()if k!='max_abs')<1e-12 and errs['max_abs']<=1
        rows.append(dict(camera=cam,checks=errs))
    out=dict(scope='synthetic arrays only, prospective camera-specific time-odd bounded witness',seed=202612270876,normalizers=SIGMA.tolist(),rows=rows)
    (Path(__file__).resolve().parent/'camera_bounded_closure_witness_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
