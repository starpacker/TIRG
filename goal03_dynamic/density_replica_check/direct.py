"""Deterministic Fourier/algebraic controls for both arms and back(). Not a proof by examples."""
import tables as t
from tables import np,home,sys,b,m,L,q,idx,K,opp
from itertools import product
from math import sqrt
import ctypes as ct
import json
def probes():
    out=[np.zeros(123)]
    for i in [0,1,15,65,110]:
        out.append(9.99*np.eye(123)[i])
    j=np.arange(123)
    dense=np.array([np.cos(j*.7)+np.sin(j*2.345),np.ones(123),(-1.)**j])
    for scale in [1.,3.4999999999,3.5000000001,9.999]:
        for r in dense:
            out.append(r*(scale/np.linalg.norm(r)))
    out.extend((3.5+u)*np.eye(123)[6]-float(b)*np.eye(123)[0] for u in [-1e-10,0,1e-10])
    return np.asarray(out,dtype='d',order='C')
def oracle(z,arm):
    # Compare ordinary-power physical potential V, its exact analytic gradient and
    # a separate direct 13^3 Fourier transform. No paired half-spectrum arithmetic.
    Q=np.array(q,float)
    n=N=2197
    b0=float(b)
    pts=np.array(list(product(range(13),repeat=3)))
    ang=(pts@np.array(t.ks).T+6)%13-6
    ang=2*np.pi*ang/13
    E=np.c_[np.ones(N),np.sqrt(2)*np.cos(ang[:,1:]),np.sqrt(2)*np.sin(ang[:,1:])]
    Z=z.copy();Z[:,0]+=b0
    f=Z@E.T
    F=E.T/N
    qj=np.array(L,dtype=float)
    J=.02*float(m)*qj/(2*qj+3*float(m))
    A=(.02*qj-J)@(1/Q)
    R=(f**4).mean(1)/24
    V=.5*(Z**2)@(1+qj)+R+b0*(Z**2)@J-A*Z[:,0]
    p=Z*(1+qj)+((f**3)@F.T)/6+2*b0*J*Z
    p[:,0]-=A
    cam=[idx[k]for k in [(1,0,0),(1,1,0),[(1,2,0),(2,1,0)][arm]]]
    cam+=list(opp[i]for i in cam)
    d=t.scalar(cam)
    T=np.eye(123,dtype=complex)
    T[1:]=0
    for i in range(1,62):
        T[i,i]=T[i+61,i]=1/sqrt(2)
        T[i,i+61]=-1j/sqrt(2);T[i+61,i+61]=1j/sqrt(2)
    zc=z@T.T;X=Z@T.T
    pot=.5*(z**2)@Q-V-float(d[1]+m*b*b/2)
    grad=z*Q-p
    terms=list(map(float,d))
    pot+=terms[2]+terms[3]*z[:,0]+(z**2)@terms[5:]
    grad+=2*z*terms[5:]
    grad[:,0]+=terms[3]
    lump=np.zeros_like(X)
    masks=np.zeros(123);masks[cam]=1
    v=(z*masks)@E.T
    raw=z@E.T
    cube=(v**3-raw**3)@F.T/6+terms[4]*z
    pos=np.zeros_like(X)
    neg=np.zeros_like(X)
    for i,a in enumerate(K):
        for j,h in enumerate(K):
            k=idx.get(tuple(x+y for x,y in zip(a,h)))
            if k is None:continue
            raw2=.01*(L[i]+L[j]-L[k])
            moving=((L[i]-L[k])*Q[i]+(L[j]-L[k])*Q[j])/(50*(Q[i]+Q[j]+Q[k]))
            G=raw2-moving
            H=float(t.R(i,j,opp[k]))
            p=G*X[:,i]*X[:,j]/3+H*zc[:,i]*zc[:,j]
            pot+=(G*X[:,i]*X[:,j]*X[:,opp[k]]/3+H*zc[:,i]*zc[:,j]*zc[:,opp[k]]).real
            lump[:,opp[k]]+=3*p
            if k in cam and not(masks[i] and masks[j]):
                pos[:,k]+=(raw2-b0/2)*zc[:,i]*zc[:,j]
                neg[:,k]+=(raw2-b0/2-2*moving)*zc[:,i]*zc[:,j]
    grad+=(lump@T).real
    # Direct physical powers above are homogeneous before the radial factor.
    s=Z.copy();s[:,0]/=40
    excess=np.maximum(0,np.sqrt((Z*s).sum(1))-3.5)
    pot-=10.25*(excess**3/3+1.75*excess**2)
    grad-=10.25*s*excess[:,None]
    out=np.c_[pot,(cube+.425*z+(pos@T.conj()).real)[:,cam],(cube+.575*z+(neg@T.conj()).real)[:,cam]]
    return out,grad/np.sqrt(Q)
def run():
    z=probes()
    assert np.max(np.linalg.norm(z,axis=1))<=10
    D,clean=t.space.gcc(home.parent/'density_replica/score.c')
    D.block.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p];D.block.restype=None
    D.single.argtypes=[ct.c_void_p]*3;D.single.restype=None
    try:
        for arm in (0,1):
            w=t.core.table(arm)
            a=np.empty((len(z),13));g=np.empty_like(z)
            D.block(w,len(z),z.ctypes.data,a.ctypes.data)
            for x,y in zip(z,g):D.single(w,x.ctypes.data,y.ctypes.data)
            A,G=oracle(z,arm)
            err=[np.max(np.abs((A-a)[:,0])),np.max(np.linalg.norm((A-a)[:,1:],axis=1)),
                 np.max(np.linalg.norm(G-g,axis=1))]
            print(arm,len(z),err,flush=True)
            assert max(err)<1.e-8
    finally:clean()
if __name__=='__main__':run()
