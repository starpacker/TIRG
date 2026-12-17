"""Deterministic matching of the two trial polynomials. No auxiliary sampling."""
import os,sys
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
here=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(here/'weakdual'))
import lensweak as lens,weakline as line
from full import Full
def test():
    tr=Full(.83,t=np.arange(64),quadratic=.9)
    i,j,k,C,D,z,R,Q=lens.tables()
    assert all(np.array_equal(u,v) for u,v in zip((i,j,k,Q),(tr.i,tr.j,tr.k,line.galerkin.q)))
    assert len({tuple(v) for v in zip(i,j,k)})==len(i)
    print('sorted triples, ordered triples',len(i),len(line.galerkin.I))
    for name,front,back in [('C',tr.C,C),('linear',tr.D,D),('variance',tr.z,z),('radial',tr.radial,R)]:
        # front times are 0..63 then 1..64, back times are 63..0.
        err=abs(front[...,63::-1]-back).max()
        same=abs(front[...,1:64]-front[...,64:127]).max()
        print(name,'max discrepancy and repeated times',err,same)
        assert err<1e-13 and same<1e-13
    M=tr.W[line.galerkin.ix[line.x,line.y]][:,np.r_[np.arange(64),127]]
    orbit=np.unique(np.sort(np.abs(line.force.wave),axis=1),axis=0,return_inverse=True)[1]
    keys,id0,row=np.unique(np.sort(orbit[line.tri],axis=1),axis=0,return_index=True,return_inverse=True)
    A,s,B=np.linalg.svd(M[id0],full_matrices=False)
    rank=14
    d0=abs(M[id0][row]-M).max()
    d1=abs((A[row,:rank]*s[:rank])@B[:rank]-M).max()
    print('orbit count and max orbit, compressed error',len(keys),d0,d1)
    assert len(keys)==53 and d1<1e-12 and d0<1e-13
    # Fixed deterministic coefficient substitutions only, no physical states.
    t=np.arange(1,5)[:,None]
    p=np.arange(-61,62)
    x=np.exp(1j*t*p**3/701.)*np.cos(p**2*t/123.)/np.sqrt(Q)
    h=np.exp(1j*t*p/17.)*np.cos(p**2*t/45.)/np.sqrt(Q)
    assert abs(x-x[:,::-1].conj()).max()<1e-15
    def front(x):
        u=tr.score(x,True)
        z=tr.z[:64]
        d=(abs(x)**2-1/Q)@tr.radial[:,:64]
        g1=u*(1-z*.5)+u**3/6
        g0=u*u*(.5-.25*z)+u**4/24+d-.5*z+.125*z*z
        return np.stack((g0,g1),axis=1)[:,:,::-1]
    density=lens.density(x)
    assert np.max(abs(density[:,:,-1]))==0
    err=np.max(abs(front(x)-density))
    par=np.max(abs(lens.density(-x)*np.array([1,-1])[None,:,None]-density))
    change=lens.series(x,h)
    serr=max(abs(change@(s**np.arange(13))-front(x+s*h)).max() for s in (-.25,0.,.25))
    print('density, parity, complex line cumulants',err,par,serr)
    assert max(err,par,serr)<1e-13
if __name__=='__main__':test()
