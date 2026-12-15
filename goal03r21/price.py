"""Displacement diagnostic for steady B current. Static nodes only."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import hess as hs
import sys,importlib.util
# Keep fast18 bound in hess. Dissipation uses fast16.
sys.modules.pop('fast',None)
import diss as di
from diss import k,q,gsample,fast_noise
import numpy as np
from scipy.linalg import eigvalsh
a,b,t=2.974,.824,.005
assert np.allclose(q,hs.q) and np.array_equal(di.u,hs.u)
def low(A):
    return eigvalsh(hs.realform(A),check_finite=False,subset_by_index=[0,0])[0]
def node(z,maps):
    N,R=maps(z)
    R=R/np.sqrt(q)
    J,g,H=hs.evaluate(z)
    M=di.mat(z)*hs.scale
    dmax=-low(-N@N)
    D=low(M)
    return [J,np.linalg.norm(g)**2,np.vdot(g,R).real,np.linalg.norm(R)**2,np.linalg.norm(N)**2,dmax,D,low(H)/2,*[low(M-np.diag(l/q)) for l in (-1.3,-.8,-.3,1.)]]
def pilot(n):
    rng=np.random.default_rng(526149154)
    maps=fast_noise()
    return np.array([node(gsample(rng),maps) for j in range(n)])
def rate(A,x=0.04,alpha=7,beta=32,P=None):
    r=1/np.geomspace(2.974,83.974,32)[:,None]
    d=np.geomspace(.015,14,98)[None,:]
    s=r*d*d
    f=1+s*(alpha+beta*s)
    fp=alpha+2*beta*s
    out=[]
    for index,(J,G,Y,R,N,n,D,H,e0,e1,e2,e3) in enumerate(A):
        c=np.maximum.reduce([D+0*r,e0-1.3*r,e1-.8*r,e2-.3*r,e3+r])
        c3,c4,c5=P[index] if P is not None else (.00343,.00113,.00021)
        cost=np.sqrt(G-2*Y*x*f+R*(x*f)**2)*d+x*(f*N+2*fp*s*n)
        cost+=d*d*(-x*f*(c+t*s*r)-H+d*(c3+d*(c4+d*c5)))
        i,j=np.unravel_index(np.argmax(cost),cost.shape)
        out.append([cost[i,j],d[0,j],s[i,j]])
    return np.array(out)
if __name__=='__main__':
    from pathlib import Path
    file=Path(__file__).resolve().parent/'explore.npy'
    if not file.exists():np.save(file,pilot(512))
    A=np.load(file)
    print('node',A.mean(0),'maximum',A.max(0),'minimum',A.min(0))
    for x in [.025,.035,.05,.065,.09]:
        for a,b in [(6,50),(8,100),(12,200),(4,200)]:
            y=rate(A,x,a,b)
            print(x,a,b,y.mean(0),y[:,0].max(),(y[:,0]>.005).sum())
