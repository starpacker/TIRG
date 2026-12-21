"""Coefficient checks and API/receipt consistency."""
from fractions import Fraction as F
from reprice3 import *
import pweight
from pathlib import Path
def algebra():
    for p in [F(2),F(4),F(7,3),*(1/(F(1,2)-F(1,r))for r in range(4,25,2))]:
        c=4*(p-1)/p**2
        d=c-2/p
        assert d>=0 and (c-2*d)*p*p/4==1
        assert d*p/2==1-2/p
        assert p*p/4*(2/p)==p/2
    rows=read(homep/'move.json')
    prev=read(site/'occ.json')['detailed']
    for k,v in rows['rows'].items():np.testing.assert_allclose(v['best'],np.minimum(v['new'],prev[k]),rtol=2e-11)
    np.testing.assert_allclose(show(rows['rows'])['all']['fees'],rows['all']['fees'],rtol=2e-11)
    # One real shape. Check p=2 against the scalar propagation formula with matching exponent choices.
    t,old,A=next(inputs())
    y=pweight.move(A.i,A.s,A.k,A.E,A.weighted,4.)
    np.testing.assert_allclose(y,rows['rows'][t]['new'][1],rtol=1e-9)
    np.testing.assert_allclose(A.raw(2.,0.),A.raw(2.,1.),rtol=2e-11)
    assert all(tuple(sorted(k))==k for k in A.weighted)
    print(rows['all']['total'])
if __name__=='__main__':
    algebra()
    if '--full'in sys.argv:
        old=read(homep/'move.json')
        for s,x in trial()['rows'].items():np.testing.assert_allclose(x['new'],old['rows'][s]['new'],rtol=2e-7)
    print('OK')
