"""Apply the common T4 and stop hinge improvements to the same readout."""
from single import R,iv,sqrt,W,F,here
import sys
sys.path.insert(0,str(here.parent/'readout'))
import price as original
from price import noise,dirichlet,mass,P,H
import radii
assert radii.H is H and original.window_action is W
assert original.folder==here.parent/'readout'

def price(even,odd,stop,verbose=True):
    iv.dps=44
    m=dirichlet.price(verbose)
    ell=mass.price(False)
    N=W.M.C.n48(F(even),F(odd),False)
    rows=radii.frontier(N,verbose)
    r=max(row[1] for row in rows)
    s=radii.support(N,verbose)
    clean=noise.lift(m,ell,r,s)
    nx=noise.cost(r,s,verbose)
    mismatch=R('.48')**2*R('3.26155e-8')
    second=(clean+nx+mismatch).b
    mu=(P.num(stop)-R('1.0784479449e-6')).a
    assert 0<mu and R('.48')*mu/250<second and r<R('.213')
    kl=(2*(mu/250)**2/second).a
    if verbose:
        print('passive, orbit, adjusted, readout, mismatch',*[float(x.b) for x in (m,ell,clean,nx,mismatch)])
        print('mean / .004, second, KL',mu,second,kl)
    W.M.rebase.guard()
    return mu,second,kl
if __name__=='__main__':price(*map(F,sys.argv[1:]))
