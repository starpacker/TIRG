"""Cross-check §8 against earlier conditional bounds, no physical samples."""
from pathlib import Path
from decimal import Decimal as d,getcontext
import json,sys
getcontext().prec=59
src=Path(__file__).resolve().parents[1]/'b_time'
sys.path.insert(0,str(src))
import b_mass as b
from mpmath import iv
R=iv.mpf;iv.dps=45
def run():
    m0=b.projected.price(False,b.mixed.grad)
    e0=b.prices(False)
    assert m0<R('3.671213586e-6') and e0<R('1.4043612585e-5')
    print('outward input checks, projected and orbit',m0.b,e0.b,flush=True)
    a=b.layer
    d0=json.loads((a.r3/'thermal.txt').read_text(encoding='utf8').splitlines()[-1])
    e,o=[b.F(d0['prep'][k]) for k in ('even','odd')]
    assert a.radii is b.radii and a.PW.prices is b.radii.prices
    a.replace()
    N=a.early(e,o)
    assert N<R('.01645910')
    r_hi=R('.109208278596424')
    s_hi=R('.087813966852987')
    r=max(x[1] for x in b.radii.frontier(N,False)); v=b.radii.support(N,False)
    assert r<r_hi and v<s_hi
    ex=b.noise.cost(r,v,False)
    assert ex<R('3.2227038803041e-7')
    print('readout noise, exact contraction inputs',ex.b,r.b,v.b,flush=True)
    # The active branch solves max a + r sqrt(ell²-a²), a<=m.
    m=d('3.671213586e-6'); ell=d('1.4043612585e-5')
    rad=d('.109208278596424')
    assert (1+rad*rad)*m*m<ell*ell
    lift=m+rad*(ell*ell-m*m).sqrt()
    tv=d('.48')**2*d('4.72e-12')
    M=lift+tv+d('3.2227038803041e-7')
    mu=d('9.0156193733e-6')
    low=2*mu*mu/d('5.4738323632e-6')
    assert M<d('5.4738323632e-6')
    assert low>d('2.9698166582e-5')
    print('upper lift and transfer, outward M, lower from final M',lift,tv,M,low)
    b.W.M.rebase.guard()
if __name__=='__main__':
    assert __debug__
    run()
