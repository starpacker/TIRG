"""Certified deterministic replacement of the original statistical baseline."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_peak'))
from account import hi,lo,read
def root(q):
    assert q>=0
    return F(isqrt((10**58*q)//1)+1,10**29)
def certify():
    x=read('density_triad/solve')
    z=read('density_triad/high')
    c=read('density_triad/count')
    E=F(read('density_outer/combined')['normalization']['energy'])
    v=read('density_union/ledger')['boost']
    d=read('density_fenchel/checked')
    table={}
    assert [r['counts'][0]for r in z['results']]==c['orbits']==[165966,2361188]
    assert [r['counts'][1]for r in z['results']]==c['oriented']
    for i,t in enumerate(('curvature','combined')):
        m=x[t]
        cost=[F(r['square'][i],z['scale'])for r in z['results']]
        y=F(m['increment_residual'])
        bound=root(y*y+sum(cost))
        assert bound<=F(m['negative'])
        center=list(map(F,m['increment_center']))
        def price(h):
            p=root(E)*h
            return [lo(center[0]-p),hi(center[1]+p)]
        table[t]=dict(negative=[hi(root(a))for a in cost],net=hi(bound),center=m['increment_center'],
                       coarse=price(F(m['negative'])),exact_lift=price(bound))
    def combine(delta):
        a,b=map(F,table['combined']['exact_lift'])
        return [lo(a+F(delta[0])),hi(b+F(delta[1]))]
    old=read('density_triad_check/ledger')
    shift=F(read('density_current_delta/account2')['history'])-F(read('density_mark_center/camera_checked')['history'])
    assert shift>0
    p,q=map(F,old['partial'])
    assert F(old['external_charge'])>shift
    return dict(partial_joint=old['partial'],partial_three_shells=[lo(p+shift),hi(q-shift)],unit='1e-6 F',energy=hi(E),base=table,
                partial_with_union=combine(v['increment']),partial_with_fenchel=combine(d['increment']),
                unpriced='ordinary zero-mode powers 0 through 4 at the third nonlinear cut',
                full_sign=None,continuous_stationary_only=True,gate_D=False,reopen=False,confirmation=False)
if __name__=='__main__':print(json.dumps(certify(),indent=1))
