"""Power bounds for a scalar Fourier Wick force via the creation commutator."""
from pathlib import Path
import sys
herep=Path(__file__).resolve().parent
sys.path.insert(0,str(herep.parent/'density_move_p'))
from reprice3 import *
from pweight import drift
from math import comb,factorial
from functools import cache
def amplitudes(k):
    # Ordered tensors of Re D_k. Fourier coordinates are a unitary transform.
    j=idx[k];coef=1./np.sqrt(f.qv)
    var=np.zeros(4);rho=np.zeros(4)
    var[1]=f.lin**2*coef[j]**2/2
    xy=f.ix.astype(np.int32)
    dot=xy@xy.T
    u=xy@np.array([1024,32,1],np.int32)
    p=u[:,None]+u
    q=p[None,:,:]+u[:,None,None]
    h2=-.5*(.412+.18*dot)*coef[:,None]*coef
    h2*=np.abs(p)==abs(u[j])
    G=h2@h2.T
    var[2]=np.trace(G)
    rho[2]=np.linalg.eigvalsh(G)[-1]
    h3=-coef[:,None,None]*coef[None,:,None]*coef[None,None,:]/12
    h3*=np.abs(q)==abs(u[j])
    h3=h3.reshape(123,-1)
    G=h3@h3.T
    var[3]=np.trace(G)
    rho[3]=np.linalg.eigvalsh(G)[-1]
    np.testing.assert_allclose(2*var[1:]*np.array([1,2,6]),force()[1:,j],rtol=1e-11)
    return var,rho
def falling(n,d):return prod(range(n-d+1,n+1))if n>=d else 0
def propagation(var,rho,nmax):
    U=np.zeros((nmax+1,nmax+1))
    for d in range(1,4):
        s=np.zeros(nmax+1)
        for n in range(nmax+1):
            s[n]=factorial(d)*var[d]
            if n>=d:s[n]+=s[n-d]
            for r in range(1,d):
                s[n]+=comb(d,r)**2*factorial(r)*falling(n,d-r)*rho[d]
            if n+d<=nmax:
                U[n,n+d]+=sqrt(s[n]);U[n+d,n]+=sqrt(s[n])
            for a in range(1,d):
                m=n+d-2*a
                if n>=a and m<=nmax:U[m,n]+=comb(d,a)*sqrt(falling(n,a)*falling(m,d-a)*rho[d])
    np.testing.assert_allclose(U,U.T,rtol=1.e-12)
    return U
@cache
def estimate(k,limit=64):
    var,rho=amplitudes(k)
    L=limit//2
    U=propagation(var,rho,3*L)
    wave=np.zeros(3*L+1);wave[0]=1.
    tab={}
    for l in range(1,L+1):
        wave=U@wave
        tab[2*l]=np.linalg.norm(wave)**(1/l)*(4**l/comb(2*l,l))**(.5/l)
    return tab
def run():
    vals={}
    for k in f.root:
        var,rho=amplitudes(k)
        a=estimate(k)
        old={str(l):drift(k,l)for l in a}
        vals[f.abc[k]]=dict(energy=var.tolist(),flatten=rho.tolist(),higher=a,old=old)
        print(f.abc[k],rho/np.maximum(var,1e-100),[(p,round(a[p],4),round(old[str(p)],4))for p in (2,8,12,16,24,32,48,64)])
    return vals
if __name__=='__main__':
    val=run()
    dest=herep/'creator.json'
    if '--store'in sys.argv:
        with dest.open('x')as g:json.dump(val,g,indent=1);g.write('\n')
    else:
        old=read(dest)
        for k,t in val.items():
            np.testing.assert_allclose(list(t['higher'].values()),list(old[k]['higher'].values()),rtol=1.e-8)
