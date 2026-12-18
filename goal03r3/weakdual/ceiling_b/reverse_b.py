"""Upper ceiling for the fixed two-moment B formula. Not an upper on KL."""
from retained import root,F,sys,iv,R,sqrt,c,q,J,P,mass,price,W,row
sys.path.insert(0,str(root/'orthogonal/ceiling'))
import hinge
from hashlib import sha256
from math import prod
import numpy as np
import json
from pathlib import Path
iv.dps=44
nu_floor=tuple(map(R,('.000747','.000438','.000223')))
def rr(t):
    x=F(t)
    return R(x.numerator)/x.denominator

def clipcost(ell):
    # Conditional frame noises: center each monomial before Minkowski.
    path=root.parent/'out/steady/anchor.npz'
    assert sha256(path.read_bytes()).hexdigest()=='490c241c2d34810c315d1d9dccafdc19bae757406c50b73219b2cf36f4da26de'
    with np.load(path) as z:
        assert all(l<R(float(x))<u for x,l,u in zip(z['var'],nu_floor,P.nu))
        assert len(z['var'])==3
    one=two=R(0)
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        ti=(c[i]*R(4)**R('.25')+(c[j]+c[k])*R(24)**R('.25'))/sqrt(R(q[j]*q[k]))
        one+=P.nu[i]*ti**2
        two+=sqrt(P.nu[j]*P.nu[k]/q[i])
    three=sqrt(prod(P.nu))
    noise=R(3)**R('.25')*(sqrt(14*one/32)+2*sum(c)*(two+three))
    clean=(12*ell**2)**R('.25')
    # x²−min(x²,b²) <= x⁴/(4 b²).
    return ((clean+noise)**4/(4*R('.48')**2)).b

def lower(e,o,verbose=False):
    base=price(verbose)
    ell=mass.price(False)
    assert ell<R('1.80443e-5')
    cost=clipcost(ell)
    edge=[row(i,4,True) for i in J]
    add=sum(nu_floor[i]*edge[i][0]/16 for i in J)
    extra=sum(nu_floor[i]*edge[i][1]/16 for i in J)
    if verbose:print('outer independent noise lower, added RMS',add.a,extra.b)
    N=W.M.C.n48(F(e),F(o),False)
    best=max(((k*(base+add-cost)-s*(ell+extra)).a,x,k,s) for k,s,x in hinge.frontier(N))
    tv=R('.48')**2*R('3.26155e-8')
    m=best[0]-tv
    if verbose:
        print('passive fourth RMS, clip, k, s, cut, raw, coupling, lower',float(ell),float(cost),float(best[2]),float(best[3]),float(best[1]),float(best[0]),float(tv.b),float(m.a))
    assert m>0
    W.M.rebase.guard()
    return m.a

def companion(verbose=False):
    path=root/'weighted/mean.npz'
    fingerprint=sha256(path.read_bytes()).hexdigest()
    assert fingerprint=='118e1ffdf81b4162412e5e3560f08a3d09066f650345e8eb778005d927018f46'
    print('weighted archive digest',fingerprint)
    with np.load(path) as z:
        assert np.array_equal(z['j'],np.arange(32))
        assert sum(map(int,z['total']))==-336089409914263
        assert np.max(z['bad'])==0 and min(z['minimum'])>2e-9
        high=max(max(F(float(x)) for x in z['mx']),max(F(float(-x)) for x in z['mn']))
        avg=sum(F(float(x)) for x in z['avg'])/32
        ms=sum(F(float(x)) for x in z['ms'])/32
    tol=F('2e-9')+high*F('1e-7')
    t=F('.8')
    n=2**18
    assert t*(high+tol)<F('.04')
    lo=avg-tol-F('1e-10')
    hi=ms+2*tol*high+tol**2+F('1e-10')
    log=n*(t*lo-t*t*hi/F('1.92'))
    pos=(18-log)/(n*t)+8*F('1.722529e-7')
    upper=F('.0026')+pos/F('1.273945' if pos>0 else '1.312916')
    if verbose:
        print('raw mean lower, ms upper, lower sum, unnormalized, trial upper',*[float(x) for x in (lo,hi,log,pos,upper)])
        print('extra risk',iv.exp(-18))
    return upper

def pair(hi,lo):
    z=rr(hi)/sqrt(lo)
    assert 0<z<1
    return (z*iv.log((1+z)/(1-z))).b

def quote(e,o,trial,stop,verbose=True):
    lo=lower(e,o,verbose)
    base=companion(verbose)
    assert 0<stop<trial<base
    diff=trial-stop+F('1.0784479449e-6')
    assert stop>F('1.0784479449e-6')
    hi=(base+diff)/250
    cap=2*rr(hi)**2/lo
    if verbose:
        print('absolute bridge and clipping, upper mean, lower second, ceiling',float(diff),float(hi),float(lo),float(cap.b))
        two=pair(hi,lo)
        print('ceiling on a distribution-free two-moment lower implication',two)
        print('with fixed .0103871893 upper, optimistic log width',iv.log(R('.0103871893')/two).a)
    return hi,lo,cap.b
if __name__=='__main__':
    if len(sys.argv)==1:
        d=json.loads((root/'prepared.txt').read_text(encoding='utf8').splitlines()[-1])
        quote(*(F(d[key][k]) for key,k in [('prep','even'),('prep','odd'),('bridge','trial'),('bridge','stop')]))
    else:quote(*map(F,sys.argv[1:]))
