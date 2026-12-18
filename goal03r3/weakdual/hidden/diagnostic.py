"""Design only. Static inflated auxiliary quadrature on hidden rejection directions."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import sys,time
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'visible/profile'))
import ether
from ether import np,st,K
from scipy.special import rel_entr

def real(x):
    return np.concatenate((x[...,:61].real*np.sqrt(2),x[...,61:62].real,x[...,:61].imag*np.sqrt(2)),axis=-1)
def fourier(a):
    t=(a[...,:61]+1j*a[...,62:])/np.sqrt(2)
    return np.concatenate((t,a[...,61:62],t[...,::-1].conj()),axis=-1)
def direct(x):
    def active(s):
        f=st.space(s)
        return .01*(2*st.spec(f*st.space(s*K))[:,st.ix]-K*st.spec(f*f)[:,st.ix])
    def clip(v):return v/np.maximum(1,np.sqrt(st.norm(v))/7.5)[:,None]
    xp=np.where(st.hi,0.,x)
    fr=active(xp)
    fr[:,st.hi]=0
    fr[:,61]=active(x)[:,61]
    fr=clip(fr)
    sign=np.where(st.hi,1.,-1.)
    def error(v,r):
        _,U,G,W,J=st.action(v)
        return clip(active(v))-r+J-G
    return np.stack((real(fr),real(error(x,fr)),real(sign*error(sign*x,-sign*fr))),axis=1)
def basis(a):
    out=[]
    norm=[]
    for j in range(3):
        v=a[:,j].copy()
        for _ in range(2):
            for u in out:v-=u*np.sum(u*v,axis=1)[:,None]
        s=np.linalg.norm(v,axis=1)
        assert s.min()>.0001
        out.append(v/s[:,None]);norm.append(s)
    b=np.stack(out,1)
    assert np.max(abs(b@b.transpose(0,2,1)-np.eye(3)))<1e-12
    return b,min(t.min() for t in norm)

def white(rng,n,b,m):
    u=rng.standard_normal((n,1,3))
    v=rng.standard_normal((n,m,123))
    z=v-(v@b.transpose(0,2,1))@b
    return u@b,z,np.sum(u*u,axis=(1,2))

def terms(rng,fn,n,m,anti=False,measures=direct):
    x=fourier(rng.standard_normal((n,123)))/np.sqrt(K+1.6)
    a=measures(x)
    b,amin=basis(a)
    u,z,l=white(rng,n,b,m)
    sc=1.001
    lr=(3+120*m)*np.log(sc)+(1-sc*sc)*(l+np.sum(z*z,axis=(1,2)))/2
    if anti:z=np.concatenate((z,-z),1)
    Y=fourier(sc*(u+z))/np.where(K==0,1.1,1.0001)
    d=fn(np.repeat(x,Y.shape[1],0),Y.reshape(-1,123)).reshape(n,-1,6)
    w=np.exp(d[:,0,0])
    e=np.sum(a[:,1]**2,axis=1)*.00025
    assert np.max(abs(e-d[:,0,2]))<1e-10
    A,B=d[:,:,4],d[:,:,5]
    r=-np.expm1(np.minimum(0,A))
    q=1-np.clip(np.exp(-.0025*np.logaddexp(0,-B/.0025)),.1,.999935)
    v=np.clip(ether.trials(x)[0].mean(1),0,9)
    gap=np.mean(rel_entr(r,q),axis=1)-rel_entr(r.mean(1),q.mean(1))
    assert np.min(gap)>-1e-12
    return np.stack([w,v,np.exp(lr),np.maximum(0,gap),np.full(n,amin)],1)
def trial(t,C):
    w,v,R,J,_=t.T
    return 16*w*R*v*np.minimum(J,v/(2*C))*(1-C*np.minimum(J,v/(2*C))/np.maximum(v,1e-300))
if __name__=='__main__':
    rng=np.random.default_rng(6841491)
    clean,fn=ether.prepare()
    try:
        for m,anti in [(4,False),(4,True),(12,False)]:
            tic=time.time()
            rows=np.vstack([terms(rng,fn,128,m,anti) for _ in range(20)])
            print(m,anti,'seconds',time.time()-tic,'raw means',rows.mean(0),'min',rows.min(0),flush=True)
            for C in (8,16,32,48,64):
                val=trial(rows,C)
                n=2**18
                lower,lam=max(((np.mean(np.log1p(k*val))-11/n)/(.636055*k),k) for k in (1.,2.,3.,4.,6.,10.))
                print(C,lower,lam,'net',lower-4/C*.027**2,'sd',np.std(val),'max',max(val),flush=True)
    finally:clean()
