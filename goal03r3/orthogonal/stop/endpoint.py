"""B estimate using a one-sided transfer and a checked conditional normal support."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parents[2]),str(here.parent)]
from goal03r3.orthogonal.stop import support as H
from goal03r3.orthogonal.stop.support import F,R,iv,sqrt
import passive as M
from passive import C,P
import contractions
from goal03r3.orthogonal import reversible_edge
import window_action
assert Path(H.__file__).resolve()==here/'support.py'

def price(even,odd,stop,verbose=True):
    iv.dps=44
    m=reversible_edge.price(verbose)
    l=contractions.price(not verbose)
    N=C.n48(F(even),F(odd),False)
    q,r,rho=window_action.window(N,R(1),verbose)
    assert r<R('.213') and l*l>(1+r*r)*m*m
    s=H.radius(N)
    raw=(m+r*sqrt(l*l-m*m)).b
    upper=(H.k*m+l*s).b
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
    M.rebase.guard()
    return mu,second,kl
if __name__=='__main__':
    assert len(sys.argv)==4
    price(*map(F,sys.argv[1:]))
