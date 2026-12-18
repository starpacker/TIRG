"""Same B lower endpoint via mixed powers and the actual five-frame noise sharing."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder))
import noise
from noise import R,iv,sqrt,H,C,P
import dirichlet,mass
from fractions import Fraction as F
import passive as old
import window_action
assert Path(dirichlet.__file__).resolve()==folder/'dirichlet.py'
assert Path(mass.__file__).resolve()==folder.parent/'capacity/mass.py'

def price(even,odd,stop,verbose=True):
    iv.dps=44
    m=dirichlet.price(verbose)
    l=mass.price(False)
    N=C.n48(F(even),F(odd),False)
    q,r,rho=window_action.window(N,R(1),verbose)
    assert r<R('.213')
    s=H.radius(N)
    clean=noise.lift(m,l,r,s)
    nx=noise.cost(r,s,verbose)
    mismatch=R('.48')**2*R('3.26155e-8')
    second=(clean+nx+mismatch).b
    loss=R('1.0784479449e-6')
    mu=(P.num(stop)-loss).a
    assert mu>0 and R('.48')*mu/250<second
    kl=(2*(mu/250)**2/second).a
    if verbose:
        print('passive second, orbit RMS, N, full radius, positive part, clean, noise, mismatch',*[float(x.b) for x in (m,l,N,r,s,clean,nx,mismatch)])
        print('mean / .004, second, KL',mu,second,kl,flush=True)
    old.rebase.guard()
    return mu,second,kl
if __name__=='__main__':
    assert len(sys.argv)==4
    price(*map(F,sys.argv[1:]))
