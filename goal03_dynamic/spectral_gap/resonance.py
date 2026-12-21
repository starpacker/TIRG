"""The 35th uniform Hermite polynomial as a signed inverse-Gram test."""
from modes import *
def test(R):
    H=bytes([Z])*35
    out=column(H)
    assert b'' not in out
    base=normal(H)
    def value(U):
        return normal(U)*F(out[U],B)**2/(F(rate(U),500)-R)/base
    new=bytes([Z])*37
    d=value(new)
    assert F(out[new],B)==F(-35,6)
    z=sum(value(U) for U in out if out[U])
    if R==110:assert z>0
    else:assert z<0
    def lower(x):
        return str(F((x*10**10)//1,10**10))
    return dict(inverse_diagonal_lower=lower(z),inverse_diagonal_upper=str(-F(lower(-z))),
                raised_only_lower=lower(d),distance_to_raised=str(F(rate(new),500)-R))
if __name__=='__main__':print(json.dumps({R:test(R) for R in (109,110)},indent=1))
