"""Direct coefficient check, no sampled inputs. Fixed camera A."""
import runpy
from pathlib import Path
from types import SimpleNamespace
from fractions import Fraction as F
import numpy as np
f=SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name('pilot.py'))))
s=f.e.shift
def direct():
    w=s.w
    sub=s.sub
    v=np.array(w)
    pair=np.full((3,122),123)
    triple=np.full((3,122,123),123)
    d=np.zeros((3,3,122),float)
    c=np.zeros((3,3,122,123),float)
    linear=np.zeros((3,3,122),float)
    white=np.array(list(map(float,s.Q))[1:])**.5
    for k,r in enumerate(s.cam()[:3]):
        linear[:,k,r-1]=s.x1(r)
        for i in range(1,123):
            u=sub(w[r],w[i]);l=s.idx.get(u)
            if l is not None:
                d[:,k,i-1]=s.x2(r,i,l);pair[k,i-1]=l
            for j in range(123):
                h=s.idx.get(sub(u,w[j]))
                if h is None:continue
                triple[k,i-1,j]=h
                c[:,k,i-1,j]=s.x3(r,i,j,h)
    def matrix(y):
        x=np.r_[y,0.]
        u=(linear+2*d*x[pair]+3*(c*x[triple])@y)*white
        return np.concatenate([u,np.roll(u.conj(),61,axis=2)],axis=1)
    return matrix
def main():
    assert f.grid==16 and sum(s.Q[1:])<F('2.933')
    r=np.array(f.fixed())
    r=np.vstack((r[:4],r[4:7],r[-1],9.95*r[7]/np.linalg.norm(r[7])))
    lib,clean=f.e.gcc(f.here/'pilot.c')
    try:
        driver=SimpleNamespace(tab=f.e.table(0),shift=s.table(),d=lib)
        get=direct()
        err=np.zeros(3);num=0
        for z in r:
            y=np.r_[0.,(z[1:62]-1j*z[62:])/np.sqrt(2.),(z[1:62]+1j*z[62:])/np.sqrt(2.)]
            curve,b=f.getrow(driver,z)
            for side in (0,1):
                for k in range(f.grid+1):
                    y[0]=(1-2*side)*k/2.-.824
                    u=get(y)
                    vv=b[:,0,:6]+y[0].real*(b[:,1,:6]+y[0].real*b[:,2,:6])
                    a=(vv[:,:3]-1j*vv[:,3:])/np.sqrt(2.)
                    a=np.c_[a,a.conj()]
                    norm=np.linalg.norm(a,axis=-1)
                    combo=np.linalg.norm((a.conj()[:,None,:]@u)[:,0,:],axis=1)
                    ev=np.linalg.eigvalsh(u@u.transpose(0,2,1).conj())
                    op=(np.sum(ev**32,axis=1))**(1/64)
                    z0=curve[:,side,k,:]
                    ja=np.minimum(combo+.00025*norm+.00032*z0[:,2],z0[:,0]*z0[:,2])+1.e-7
                    expected=np.array([norm+.00032,ja,op+2.e-6+.00025]).T
                    err=np.maximum(err,abs(z0[:,:3]-expected).max(axis=0))
                    assert (z0[:,1]>=combo-1.e-11).all()
                    assert (z0[:,2]**2>=ev[:,-1]).all()
                    num+=len(z0)
        print('endpoint triples, maximum errors',num,err)
        assert max(err)<1.e-7
    finally:clean()
if __name__=='__main__':
    assert __debug__
    main()
