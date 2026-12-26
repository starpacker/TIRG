"""Deterministic pointwise checks and a non-inferential static diagnostic."""
import os,sys
for s in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[s]='1'
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_replica'))
from core import gcc,table,ct,q,u,Q,v,modes,realspace,angles,np,json
arm=list(angles())[0][0]

class Kernel:
    def __init__(self):
        self.d,self.clean=gcc(here/'low_mode.c')
        self.d.low_batch.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_double,ct.c_void_p]
        self.d.low_batch.restype=None
        self.d.block.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p]
        self.d.block.restype=None
        self.table=table(0)
    def bounds(self,z,r=(0.,),tau=.03):
        z=np.ascontiguousarray(z,dtype='d')
        r=np.ascontiguousarray(r,dtype='d')
        assert z.shape==(len(z),123) and r.ndim==1 and np.all(r>=0) and tau>=0
        ans=np.empty((len(z),len(r),2,11))
        self.d.low_batch(self.table,len(z),z.ctypes.data,len(r),r.ctypes.data,tau,ans.ctypes.data)
        return ans
    def field(self,z):
        z=np.ascontiguousarray(z,dtype='d')
        out=np.empty((len(z),13))
        self.d.block(self.table,len(z),z.ctypes.data,out.ctypes.data)
        return out

def static(i):
    # Replay exactly the first three tilted blocks of density_replica/screen.py.
    assert i in range(3)
    z=np.random.default_rng([190265,1,i]).normal(size=(8192,123))
    scale=np.ones(123)
    scale[0]=2.4
    scale[arm]=1.4
    l=scale.prod()*np.exp(-.5*((z*z)@(scale**2-1)))
    z*=scale/np.sqrt(q)
    return z,l

def physical(z,tau):
    """Independent complex FFT and three Cartesian physical gradients."""
    y=modes(z)
    y[:,0]=0
    Z=realspace(y,v)
    Y=realspace(y,arm)
    Zk=realspace(y*Q,v)
    G=sum(realspace(y*(3j*u[:,i]),v)**2 for i in range(3))
    t=(z[:,:1]+.824)
    B=-(t+Zk)-(t+Z)**3/6+.02*G
    p=np.sum(z[:,arm]**2,axis=1)
    s=np.sum(z[:,1:]**2,axis=1)
    B0=B.mean(1)
    VB=(B*Y).mean(1)
    t=t[:,0]
    L=tau/16*(56*p*p*t**6+8*B0*t**7*p*p+t**8*(32*p+4*p*VB))
    U=(.02*G-Z**3/6).mean(1)
    D=(Y*Z**2).mean(1)
    E=(Y*(.02*G-Z**3/6-Zk)).mean(1)
    coeff=np.zeros((len(z),11))
    coeff[:,6:]=tau/16*np.column_stack([56*p*p,8*U*p*p,(32+4*E)*p-(8+4*s)*p*p,-2*D*p,-10*p*p/3])
    return coeff,L

def check(kernel):
    from fractions import Fraction as F
    assert np.all(Q[arm]==[10,19,46]*2)
    qq=[F(int(k))+F('1.974')for k in Q]
    assert 1/min(qq[1:])<F('.289')**2
    assert sum(1/qq[k] for k in arm)<F('.55143')**2
    assert sum(1/x**2 for x in qq[1:])<F('.32588')**2
    assert max((int(Q[i])-10)/qq[i] for i in arm)<F('.86627')**2
    assert F('2.44949')**2>6
    z=static(0)[0][:95].copy()
    z[:7,1:]=0
    for j,i in enumerate(arm):
        z[j+1,i]=1.
    z[7:12,arm]=0
    z[12:15,0]=[0.,-.824,-1.648]
    tau=.04
    r=[0.,.001,.05,.5,2.,6.]
    bounds=kernel.bounds(z,r,tau)
    c=bounds[:,0,0]
    assert np.array_equal(c,bounds[:,0,1])
    f,L=physical(z,tau)
    pt=np.sum(c*(z[:,:1]+.824)**np.arange(11),axis=1)
    assert np.max(abs(c-f)/(1+abs(f)))<1e-12 and np.max(abs(pt-L)/(1+abs(L)))<1e-11
    d=static(1)[0][:len(z)]
    d[:,0]=0
    d/=np.sqrt((d*d*q).sum(1,keepdims=True))
    directions=[d]+[np.tile(np.eye(123)[i]/np.sqrt(q[i]),(len(z),1)) for i in arm]
    violation=0.
    for direction in directions:
        for j,x in enumerate(r[1:],1):
            lo,hi=bounds[:,j].transpose(1,0,2)
            shifted=kernel.bounds(z+x*direction,(0.,),tau)[:,0,0]
            violation=max(violation,float(np.max(np.maximum(lo-shifted,shifted-hi)/(1+abs(shifted)))))
    assert violation<1.e-12
    return dict(states=len(z),radii=r,directions=len(directions),
                coeff_relative=float(np.max(abs(c-f)/(1+abs(f)))),
                generator_relative=float(np.max(abs(pt-L)/(1+abs(L)))),
                box_violation=violation)

def pilot(k):
    L,C=160.,15.
    rows=[]
    for i in range(3):
        z,l=static(i)
        a=k.field(z)
        c=k.bounds(z,tau=1.)[:,0,0,:]
        lf=np.sum(c*(z[:,:1]+.824)**np.arange(11),axis=1)
        rows.append(np.c_[l,a[:,0],np.sum(a[:,1:7]**2,axis=1)**2,
                          np.sum(a[:,7:]**2,axis=1)**2,lf])
    l,w,gp,gm,lf=np.vstack(rows).T
    M=L*np.logaddexp(0,np.log(C)-w)
    out=dict(rows=len(l),L=L,C=C,arm='A',purpose='screen only, no confidence claim')
    for name,g in (('plus',gp),('minus',gm)):
        out[name]=[]
        for tau in (0.,.02,.03,.04):
            H=g+tau*lf
            gain=L*np.exp(w)*np.expm1(np.minimum(H,M)/L)
            exc=np.maximum(H-M,0.)
            out[name].append(dict(tau=tau,gain=float(np.mean(l*gain)),tail2=float(np.sqrt(np.mean(l*exc**2))),
                                  counts=int(np.sum(exc>0)),positive_gain=float(np.mean(l*np.maximum(gain,0.)))))
    return out

if __name__=='__main__':
    k=Kernel()
    try:
        answer=dict(check=check(k),pilot=pilot(k))
    finally:
        k.clean()
    print(json.dumps(answer,indent=2))
    path=here/'screen.json'
    if '--write' in sys.argv:
        with path.open('x',encoding='utf8') as a:
            json.dump(answer,a,indent=2)
            a.write('\n')
    elif path.is_file():
        ref=json.loads(path.read_bytes())
        for s in ('plus','minus'):
            for a,b in zip(answer['pilot'][s],ref['pilot'][s]):
                assert a.keys()==b.keys() and all(abs(v-b[k])<1e-9 for k,v in a.items())
