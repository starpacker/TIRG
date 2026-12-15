"""Static Hessian of J under the shifted Gaussian, no trajectories."""
from pathlib import Path
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'goal03r18'))
import numpy as np
from scipy.sparse import csr_matrix
from scipy.linalg import eigvalsh
import local as model
from time import perf_counter

k,u=model.k,model.wave
def code(x):return (x+6)@np.array([169,13,1])
mass=2.974
q=k+mass
n=123
center=np.eye(n)[61]*.824
inverse=1/np.sqrt(q)
scale=inverse[:,None]*inverse[None,:]
A=model.abc
# All 3 cyclic permutations of each shell-ordered triad.
i,j,l=np.vstack((A,np.roll(A,-1,axis=1),np.roll(A,1,axis=1))).T
default=(1.,.84,-.61)
unique=np.unique(i)
sel=np.searchsorted(unique,122-i)
ii=np.arange(n)
sumk=k[:,None]+k[None,:]
kdiff=9*((u[:,None]-u[None,:])**2).sum(2)
quad=.02*(sumk-kdiff)
grad=.02*(k[None,:]+kdiff-k[:,None])
diff=code(u[:,None]-u[None,:])
contact=code(u)
pair=code(u[:,None]+u[None,:]).ravel()
conv=csr_matrix((np.ones(n*n,complex),(pair,np.arange(n*n))),shape=(13**3,n*n))
weights=csr_matrix((np.ones(len(i),complex),(122-i,np.arange(len(i)))),shape=(n,len(i)))
def mul(x):
    out=np.zeros(13**3,complex)
    out[contact]=x
    return out[diff]

def evaluate(x,weights3=default):
    """Return J, whitened gradient and whitened Hermitian Hessian."""
    c=np.repeat(np.asarray(weights3,float)/24,24)
    x2=conv@np.outer(x,x).ravel()
    X=mul(x)
    square=x2[diff]
    B=-(1+k)*x-(square@x)/6+.01*(2*(X@(k*x))-k*x2[contact])
    L=-.5*square+grad*X
    L[ii,ii]-=1+k
    s=weights@(c*x[j]*x[l])
    P=np.zeros((len(unique),n),complex)
    np.add.at(P,(sel,j),c*x[l])
    np.add.at(P,(sel,l),c*x[j])
    z=B[unique]
    J=np.vdot(s,B).real
    g=L.conj().T@s+P.conj().T@z
    # P is sparse and affects only shell columns.
    cross=P[:,unique].conj().T@L[unique]
    H=quad*mul(s)-(conv@np.outer(s,x).ravel())[diff]
    H[unique]+=cross
    H[:,unique]+=cross.conj().T
    np.add.at(H,(122-j,l),c*B[i])
    np.add.at(H,(122-l,j),c*B[i])
    return J,inverse*g,H*scale

def realform(H):
    m=61
    out=np.empty((n,n))
    a=H[:m,:m]
    b=H[:m,:m:-1]
    out[:m,:m]=(a+b).real
    out[m+1:,m+1:]=(a-b).real
    out[:m,m+1:]=(b-a).imag
    out[m+1:,:m]=(a+b).imag
    out[:m,m]=np.sqrt(2)*H[:m,m].real
    out[m+1:,m]=np.sqrt(2)*H[:m,m].imag
    out[m,m]=H[m,m].real
    out[m,:m]=out[:m,m]
    out[m,m+1:]=out[m+1:,m]
    return out

def draw(rng):
    z=rng.normal(size=n)
    low=(z[:61]+1j*z[62:])/np.sqrt(2.)
    return np.r_[low,z[61],low[::-1].conj()]

def fft_value(x,weights3=default):
    # Independent 16^3 spatial quadrature.
    local=model
    y=local.space(x[None,:])
    y2=local.spec(y*y)[0]
    B=-(1+k)*x-local.spec(y**3)[0]/6+.01*(2*local.spec(y*local.space((k*x)[None,:]))[0]-k*y2)
    return (B[A]*np.roll(x[A],1,axis=1)*np.roll(x[A],-1,axis=1)).real.mean(0)@np.asarray(weights3,float)

def check():
    rng=np.random.default_rng(2982711)
    err=[]
    for c in [default]*5+list(np.eye(3)):
        x=draw(rng)*inverse+center
        z=draw(rng)
        J,g,H=evaluate(x,c)
        p=np.array([-2,-1,0,1,2,3])*.25
        y=np.array([fft_value(x+t*z*inverse,c) for t in p])
        co=np.linalg.solve(np.vander(p,6,increasing=True),y)
        ev=eigvalsh(realform(H))
        err.extend([abs(co[0]-J),abs(co[1]-np.vdot(z,g)),abs(2*co[2]-np.vdot(z,H@z)),
                    abs(ev-eigvalsh(H)).max(),np.max(np.abs(H-H.conj().T))])
    print('max FFT and spectral discrepancy',max(err))
    assert max(err)<1.e-12

def pilot(size):
    rng=np.random.default_rng(6157214)
    out=[]
    t=perf_counter()
    for _ in range(size):
        J,g,H=evaluate(center+inverse*draw(rng))
        A=realform(H)
        ev=eigvalsh(A,check_finite=False)
        out.append([J,np.linalg.norm(g),np.linalg.norm(ev),np.abs(ev).max(),max(ev[-1],0),max(-ev[0],0)])
    print('static nodes',size,'ms/node',1000*(perf_counter()-t)/size)
    a=np.array(out)
    print('mean, SD J',a[:,0].mean(),a[:,0].std())
    print('gradient, H HS, H op, top, -bottom')
    for p in [2,3,4,6]:
        print('p',p,'moment',(a[:,1:]**p).mean(0),'Lp',(a[:,1:]**p).mean(0)**(1/p))
    print('max',a[:,1:].max(0))
if __name__=='__main__':
    check()
    pilot(int(sys.argv[1]) if len(sys.argv)>1 else 2048)
