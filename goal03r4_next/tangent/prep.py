"""Static diagnostic for the hidden initial Stein lift of the T4 even trial."""
from pathlib import Path
import numpy as np,sys
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'goal03r4_next/gauge'),str(root/'goal03r3/weakdual')]
from pilot import st, fourier,real,K
import lensweak
j1,j2,j3,C,L,z,D,Q=lensweak.tables()
assert all(K==9*(st.wave**2).sum(1))
def hidden(arm):
    axes=np.asarray([[1,0,0],[1,1,0],[1,2,0] if arm=='A' else [-2,-1,0]])
    v=(st.wave[:,None]==np.vstack((axes,-axes))).all(-1).any(1)
    assert v.sum()==6
    return ~v
def dot(x,y):return np.sum(x.conj()*y,axis=1).real
def geom(arm,exponent):
    H=hidden(arm)
    # Allocate each factor over the coordinates available for integration by parts.
    w=Q**exponent*H
    a=np.stack((j1,j2,j3))
    i,j,k=a.repeat(1,0).ravel(),np.roll(a,1,axis=0).ravel(),np.roll(a,-1,axis=0).ravel()
    u=np.tile(C[:,15],3)
    den=w[i]+w[j]+w[k]
    v=np.divide(u*w[i]/Q[i],den,out=np.zeros_like(u),where=den>0)
    div=np.sum(v*((122-i==j).astype(int)+(122-i==k)))
    ix=np.argsort(i)
    ends=np.r_[0,np.cumsum(np.bincount(i))[:-1]]
    assert len(ends)==123
    def field(x):
        B=x[:,j]*x[:,k]
        vec=np.add.reduceat((B*v)[:,ix],ends,axis=1)[:,::-1].copy()
        grad=np.add.reduceat((B*u)[:,ix],ends,axis=1)[:,::-1].copy()
        vec[:,61]+=(L[15]+div)/Q[61]
        grad[:,61]+=L[15]
        dc=div*x[:,61].real
        assert np.max(abs(vec[:,~H]))<1.e-15
        assert np.max(abs(vec-vec[:,::-1].conj()))<1.e-14
        return vec,grad,dc
    return field
def columns(x,field):
    # e=E4(u)+D, B=a(u) v+b_D.
    _,U,G,_,_=st.action(x)
    w=np.exp(.3*dot(x,x)-U)
    vec,grad,dc=field(x)
    u=(x[:,j1]*x[:,j2]*x[:,j3]).real@C[:,15]+x[:,61].real*L[15]
    E,O=lensweak.density(x)[:,:,15].T
    t=z[15]
    a=u*(.5-t/4)+u**3/24
    ap=(.5-t/4)+u**2/8
    # vector b_D moves all modes here except non-hidden
    H=hidden('A')
    dv=D[:,15]*H/Q
    bD=x*dv
    U0=np.zeros_like(x)
    U0[:,61]=1.
    v0=np.zeros_like(x)
    v0[:,61]=vec[:,61]
    f0=dc*0
    # velocity v0 divergence = d/dx0 of its zero component
    a0=np.flatnonzero((j1==61)&(j2==61)&(j3==61))
    dv0=2*x[:,61].real*float(C[a0[0],15])/Q[61] if len(a0) else f0
    q=dot(x,x)
    W0=x[:,61].real
    cross=G[:,61].real-Q[61]*W0
    # feature: coefficient, primitive, divergence
    entries=[(a,ap,vec,dc),(f0+1,f0,bD,f0+dv.sum()),(u,f0+1,U0,f0),
             (a,ap,v0,dv0),(u**3,3*u**2,U0,f0)]
    P=[]
    V=[]
    for f,df,B,d in entries:
        P.append(f*(dot(G,B)-d)-df*dot(grad,B))
        V.append(B*f[:,None])
    return w,E,O,np.stack(P,1),np.stack(V,2)
def run(size,exponent,seed=450):
    field=geom('A',exponent)
    rng=np.random.default_rng(seed)
    M=0
    N=0
    for i in range(size//128):
        x=fourier(rng.standard_normal((128,123)))/np.sqrt(K+1.6)
        w,e,o,p,v=columns(x,field)
        f=np.column_stack((1+0*o,e,o,p))
        M=M+f.T@(w[:,None]*f)
        y=v.reshape(-1,v.shape[-1])
        N=N+(y.conj().T@(w.repeat(123)[:,None]*y)).real
    M,N=M/M[0,0],N/M[0,0]
    print('exponent, mean, rms(e), rms(o)',exponent,M[0,1],np.sqrt(M[1,1]),np.sqrt(M[2,2]))
    for k in (1,2,3,5):
        for price in ([0,.05,.25] if k==5 else [0]):
            mu=M[1,3:3+k]
            s=M[3:3+k,3:3+k]
            t=N[:k,:k]
            b=np.linalg.solve(s+price*t,mu)
            print('static,velocity, coeff',np.sqrt(M[1,1]+b@(s@b-2*mu)),np.sqrt(b@t@b),b,flush=True)
if __name__=='__main__':
    for alpha in [1.,0.,2.]:
        run(4096,alpha)
