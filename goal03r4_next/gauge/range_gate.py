"""One-sided charge for the comparison gate with its sextic term removed."""
from mpmath import iv
from fractions import Fraction as F
import wick
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/weakdual/excess'))
from chaos import diagrams
iv.dps=40
R=iv.mpf
def price():
    s,a,b=wick.norms()
    assert a<F('.278')**2*s and b<F('.14')**2*s
    assert diagrams(12,(1000,278,140,278,1000))*s**6<F('.08076')**12
    k=R('2.6')
    assert k**4>45 and k/6<R('.44')
    assert 1+R('.082')**2*k/2<R('1.01')
    assert iv.sqrt(R('.002'))*k<R('.117')
    threshold=R('.47')
    q=1-R('.000065')
    assert -iv.log(1-q)<R('9.65') and iv.log(10)<R('2.31')
    C=R('4.6')
    def fx(g):return 16*(9*g+C*g*g)
    assert iv.exp(R('.54'))<R('1.72')
    allx=fx(R('9.65'))*R('1.72')
    b=iv.sqrt(R('.0005'))*(R('7.5')+R('.44')*R('3.3')**3)
    worst=fx(R('9.65'))*iv.exp(R('.3')*R('3.3')**2-R('3.3')**4/24)
    # Above 3.3 W decreases. On the rest use a finite closed cover.
    print('unconditional max, high-norm max, shift',allx.b,worst.b,b.b)
    for i in range(1650):
        l=R(i)/500
        y=R(i+1)/500
        m=R('1.01')*y+R('.0026')*(R('7.5')+R('.44')*y**3)
        v=R('.246')
        M=(m**4+6*v*m*m+3*v*v)**R('.25')+7*R('.117')
        d=threshold+R('.44')**2*M**6/4000
        p=q*iv.exp(-d)
        g=max(R('2.31'),-d*p+(1-p)*iv.log((1-p)/(1-q)))
        worst=max(worst,(fx(g)*iv.exp(R('.3')*y*y-l**4/24)).b)
    # For d increasing, derivative of D(p||q) is
    # p log(q/(1-q)) + p log((1-p)/p) <= 9.65 + 1/e < 10.03.
    assert 1/iv.exp(1)+R('9.65')<R('10.03')
    lip=R('10.03')*R('1.72')*16*(9+2*C*R('9.65'))
    power=R(144)/13
    prob=iv.exp(6*b*b)*(R('.08076')/threshold)**power
    excess=allx*iv.exp(-R(49)/2)+lip*prob*threshold/(power-1)
    print('cutoff, derivative, excess',worst.b,lip.b,excess.b)
    assert worst<2070 and excess<R('.00004')
    return 2070,F('.00004')
if __name__=='__main__':price()
