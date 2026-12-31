"""Exact scale checks for the one-window argument. No physical integrations."""
from fractions import Fraction as Q

def check():
    # For the unit-time conditional Poincare estimate use exp(.468) <= 1/(1-.468/2)^2.
    t=Q('.468')
    C1=Q(8,3)*((1-t/2)**(-2)-1)/t
    assert C1<5, C1
    n, d, h=Q('4.4'), Q('.001'), Q('1e-7')
    assert 4*h*n*C1+4*n*h*h<d/4
    # The rarity of B is measured for one predetermined h.
    length=Q(-1,10)
    bad_tail=1-20*length
    bad_drift=3
    assert bad_tail>=bad_drift
    assert 1+5*length>0
    bad_mass=1+Q(2,3)*bad_drift
    assert bad_mass==3
    rate=Q(-2,3)
    assert rate*bad_mass+2==0   # h^3 R^2
    assert rate*(bad_mass-1)<0  # h^3/h
    assert (Q('0.065')*9-6*Q('.0972'))>0
    print("PASS: unit-window costs, conditional bad measure O(h^3), and R^(-2/3) balance.")
if __name__=="__main__":
    check()
