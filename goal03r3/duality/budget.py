"""Exploratory cost only; no confidence assignment. Inputs are fixed for comparisons."""
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
time=np.arange(64)
from scipy.linalg import svdvals
def controls():
    a=np.load(here/'harmonic.npz')
    # Radius weights follow the diagnostic signal levels
    proxy=np.array([[5.,4.,3.5,2.7,1.8,1.1,.8,.65],[1.4,1.5,2.,2.,.8,.34,.42,.34]])
    y=np.stack([np.interp(time,[0,9,15,16,21,30,48,63],h) for h in proxy])
    w=np.sqrt(np.maximum(0,63-time)/63)**1.3/(y+.2)
    return w/w.sum(1)[:,None],y
def rates(cap):
    # Column t of X: m=62-i-t
    m=62-time[None,:]-time[:,None]
    c=2*np.maximum(m,0)*cap/64
    f=np.where(m>=0,np.sqrt(np.cosh(c)),0.)
    g=np.sqrt(np.sinh(c))
    return f,g
def norm(mat,a,b):
    valid=np.outer(a,b)>0
    d=np.zeros_like(mat)
    assert not (mat[~valid]!=0).any()
    d[valid]=mat[valid]/np.sqrt(np.outer(a,b)[valid])
    return svdvals(d)[0]
def report(cap=.9):
    a=np.load(here/'harmonic.npz')
    w,y=controls()
    f,g=rates(cap)
    u=np.ones(64)/64
    cost=np.array([[norm(mat,u,p) for p,mat in zip(w,pair)] for pair in ((f,g),(g,f))])
    print('Schur via SVD',cost)
    print('weights n times',np.round(64*w[:,::4],2))
    print('pilot noise RMS x1e6',np.sqrt(np.sum(w*a['one'],axis=1)))
    m=np.sqrt(np.sum(w*y*y,axis=1))
    print('price RMS x1e6',m)
    for s in (np.array([.6,1.9]),np.array([1.4,3]),np.array([1.5,4]),np.array([1.7,6.5])):
        c=s*1e-4@cost
        print('adjoint',s,'price',c,'res, cost (x1e6)',*[float(c@x) for x in (m,[4,2],[5,2.5],[6.,4],[8.,5.])])
if __name__=='__main__':report()
