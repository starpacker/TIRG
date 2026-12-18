"""Passive spectral lower price for the true clipped A witness power under K."""
from pathlib import Path
import sys
import numpy as np
from hashlib import sha256
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(here.parent/'powerloss'))
from price_a import corrected,W,iv,R,sqrt,h,F,mu,radii
from power_tv import totalvariation,clip
import dirichlet,hinge
from single import data
assert Path(dirichlet.__file__).resolve()==here.parent/'readout/dirichlet.py'
iv.dps=44
def passive(d,verbose=False):
    G=d['G']
    _,a2,vm,_=data()
    t=2*h
    # A centered proposal power increment has conditional mean delta, scale S.
    S=mu.b-2*h+h*h*G(2)**2
    S2=(d['U'][2]**R('.25')+h*G(4))**2
    u2=h*(2*sqrt(a2-1)+h*G(4)**2)
    u4=h*(2*(1+d['U'][4]**R('.125')*G(8))+h*G(8)**2)
    # The delta times third cumulant contribution is signed.
    deltaS=h*(2*S-2*(2*mu.a-2*h*a2-h**2*sqrt(a2)*G(4)**2)+h*S2*G(4)**2)
    fourth=u4**4+6*(t*t*u2**2+2*t*u4**2*S2)
    fourth+=4*(2*t**3*h**2*G(2)**2+6*t*t*deltaS)
    fourth+=9*t**4+36*t**3*S+12*t*t*S2**2
    unaccepted=4*h*(mu.a-2*h)+4*h*h
    reject=sqrt(R('.008767')*fourth/2)
    accepted=unaccepted-reject
    # Taylor around the frozen single-leg contraction. The residual
    # identity is that of readout/dirichlet.py, before paying Var F.
    a=dirichlet.P.a[0]
    rate=2*a-1
    x4=dirichlet.P.xnorm(0,4)
    kappa=R('.008767')
    R2=8*h*h*kappa+sqrt(kappa)*(8*h**3*G(4)**2+h**4*G(8)**4)
    norm=2*h*x4*dirichlet.drift4(0)+sqrt(h**4*G(4)**4+R2)
    coef=1-rate**16-16*rate**15*(1-rate)
    assert coef>0 and 0<rate<1
    lag=2*coef*vm+16*rate**15*accepted-16*15*norm**2
    if verbose:print('raw, fourth upper, rejection upper, residual, passive lower',*[float(t.mid) for t in (unaccepted,fourth,reject,norm,lag)])
    assert lag>0
    return lag.a

def lower(even,odd,verbose=False):
    d=corrected()
    base=passive(d,verbose)
    N=W.M.C.n48(F(even),F(odd),False)
    rows=radii.frontier(N,False)
    B,V,l,u=W.c.price4(R('.93'),R('.08'),d,True)
    fee=max((2*(r*sqrt(B+V)+q*sqrt(B-l*l)+rho*sqrt(V))).b for q,r,rho in rows)
    hard,t=max(((k*base-4*s*sqrt(B+V)).a,x) for k,s,x in hinge.frontier(N))
    ordinary=(base-fee).a
    if verbose:print('reference lower transferred, pointwise lower, cut',float(ordinary),float(hard),float(t))
    # The two independent complex readouts have common frozen variance.
    path=root.parent/'out'/'steady'/'anchor.npz'
    assert sha256(path.read_bytes()).hexdigest()=='490c241c2d34810c315d1d9dccafdc19bae757406c50b73219b2cf36f4da26de'
    with np.load(path) as z:
        nu=R('.000747')
        assert nu<R(float(z['var'][0]))<R('.000748')
    hidden=min((2*mu.a-(q+r)*sqrt(mu.b/30)).a for q,r,_ in rows)
    assert hidden>0
    added=2*nu*hidden+2*nu**2
    m=R('2.36')
    s=R('.100748')
    prob=iv.exp(-m/s)
    cost=max(((q+r)*sqrt((8*m*m*s*s+24*m*s**3+24*s**4)*prob)).b for q,r,_ in rows)
    cost+=4*s*(m+s)*prob
    da,db=totalvariation()
    assert db<R('3.26155e-8')
    shift=clip(m,F('.9'))+m*(da+db)
    val=max(ordinary,hard)+added-cost-m*m*db
    W.M.rebase.guard()
    if verbose:
        print('ordinary fee, noise, clipping, transfer',*[float(v.b) for v in (fee,added,cost,m*m*db)])
        print('second lower, reversed sign mean clipping and coupling fee',val.a,shift.b)
    assert val>0
    return val.a,shift.b
if __name__=='__main__':
    lower(*sys.argv[1:],True)
