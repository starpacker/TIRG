"""Optimistic floor for the joint width of the four fixed pricing formulas.
Neither an information lower bound nor a bound on other certification methods.
"""
from pathlib import Path
from mpmath import iv
from fractions import Fraction as F
import json
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'visible/ashen'))
from direction import R,prices,sharp,fee
iv.dps=49

def test(a,b,t):
    def rr(x):
        f=F(x)
        return R(f.numerator)/f.denominator
    # Floor for the chosen formula, even when all subtracted errors on the lower
    # side and all nonnegative static and preparation costs on the upper side vanish.
    assert -rr(a)<R('9.281')
    assert rr(t)<R('.002494')
    assert rr(b)>R('.00001174')
    low_a=2*R('9.281e-6')**2/R('.004735')
    low_b=2*(R('.002494')/250)**2/R('.00001174')
    # The centered power second-moment price retains at least the passive lag.
    # Both prices use the nonnegative .000334050 dynamic and the fixed tail fee.
    upper_a,js=[],[]
    for (_,L,_,_,M),(w,C) in zip(prices(),sharp()):
        gap=R('.000334050')/(1-iv.exp(-L))
        upper_a.append((C*gap+fee(w)).a)
        js.append((M*gap).a)
    high_a=min(upper_a)
    high_b=4*min(js)
    loga=iv.log(high_a/low_a)
    logb=iv.log(high_b/low_b)
    print('fixed formula: ceiling for reported lower A,B, floor for reported upper A,B')
    for x in (low_a.b,low_b.b,high_a,high_b):print(x)
    print('optimistic log widths A B contrast',loga.a,logb.a,(loga+2*logb).a)
    return (loga+2*logb).a

if __name__=='__main__':
    v=json.loads((root/'lower_check.txt').read_text().splitlines()[-1])
    test(v['back']['signed'],v['triple']['second'],v['bridge']['trial'])
