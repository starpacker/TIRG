"""B second moment after preserving the total conditional mass of all acceptance words."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path[:0]=[str(folder),str(folder.parents[2])]
import lag,mass
from goal03r3.orthogonal.stop import support
from goal03r3.orthogonal.stop.support import F,R,iv,sqrt
import passive as old
from passive import C,P
import window_action
assert Path(mass.__file__).resolve()==folder/'mass.py'
def price(even,odd,stop,verbose=True):
    iv.dps=44
    m=lag.price(verbose)
    l=mass.price(verbose)
    N=C.n48(F(even),F(odd),False)
    q,r,rho=window_action.window(N,R(1),verbose)
    assert r<R('.213') and l*l>(1+r*r)*m*m
    s=support.radius(N)
    raw=(m+r*sqrt(l*l-m*m)).b
    upper=(support.k*m+l*s).b
    clean=min(raw,upper)
    nx=C.noise(r).b
    mismatch=R('.48')**2*R('3.26155e-8')
    second=(clean+nx+mismatch).b
    loss=R('1.0784479449e-6')
    mu=(P.num(stop)-loss).a
    assert mu>0 and R('.48')*mu/250<second
    kl=(2*(mu/250)**2/second).a
    if verbose:
        print('passive second, orbit RMS, N, full radius, regular, positive part, noise, mismatch',*[float(x.b) for x in (m,l,N,r,raw,upper,nx,mismatch)])
        print('mean / .004, second, KL',mu,second,kl,flush=True)
    old.rebase.guard()
    return mu,second,kl
if __name__=='__main__':
    assert len(sys.argv)==4
    price(*map(F,sys.argv[1:]))
