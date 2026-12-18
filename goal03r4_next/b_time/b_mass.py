"""Use the same original H(.9) second moment as the updated A endpoint."""
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'b_noise'))
from edge import *
from goal03r4_next.a_lower.layer import second as layer
assert layer.radii is radii and layer.PW.prices is radii.prices
def price():
    iv.dps=45
    d=json.loads((layer.r3/'thermal.txt').read_text(encoding='utf-8').splitlines()[-1])
    e,o=[F(d['prep'][k]) for k in ('even','odd')]
    layer.replace()
    N=layer.early(e,o)
    rows=radii.frontier(N,True)
    r=max(row[1] for row in rows)
    v=radii.support(N,True)
    assert r<R('.213')
    # Fixed outward ceilings after the 10aaff4 mixed contraction fix.
    avg=R('3.671213586e-6')
    orbit=R('1.4043612585e-5')
    extra=noise.cost(r,v,False)
    true=(noise.lift(avg,orbit,r,v)+extra+R('.48')**2*R('4.72e-12')).b
    mu=R('9.0156193733e-6')
    assert true>R('.48')*mu
    low=(2*mu**2/true).a
    display('r,v,extra,M,L,DW',r,v,extra,true,low,2*iv.log(low/R('2.5787746516e-5')))
    assert true<R('5.4738323632e-6')
    assert low>R('2.9698166582e-5')
    assert 2*mu**2/R('5.4738323632e-6')>R('2.9698166582e-5')
    assert 2*iv.log(R('2.9698166582e-5')/R('2.5787746516e-5'))>R('.28237174')
    W.M.rebase.guard()
if __name__=='__main__':
    assert __debug__
    price()
