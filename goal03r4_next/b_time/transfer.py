"""Entire H(.55) to K_g telescope, frozen ±.48 readout, no stopped proposal process."""
from pathlib import Path
from fractions import Fraction as F
import math,sys
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parents[1]),str(here.parents[1]/'goal03r3/lower_fix')]
import drifts
from goal03r4_next.a_lower.cone import force
from mpmath import iv
iv.dps=47
R=iv.mpf
sqrt=iv.sqrt
D=R('.55')
h=R('.001')
def rr(x):
    x=F(x)
    return R(x.numerator)/x.denominator
def price():
    drifts.start('fresh')
    arc=drifts.T.arc(24,True)
    m=R('.48')
    assert arc<R('.133075')
    drifts.S.check()
    r=R(7)
    clip=iv.exp((r-1)*D)*arc*(arc/m)**(24*(1-1/r)-1)
    # No use of parity: |clip(O)-O| <= |O| 1_{|O| > m}.
    print('arc(24) and clipping',arc.b,clip.b,flush=True)
    def rare(k):
        p=rr(force.probability(F(k,100)))
        assert p<iv.exp(-D)
        return iv.exp(-(sqrt(-iv.log(p))-sqrt(D))**2)
    # TV of normal translation at fixed x. Prefix length <=64.
    tv=64*(rare(300)+sum(rare(k)/(80*sqrt(iv.pi)*(sqrt(R(k+1))+sqrt(R(k)))) for k in range(55,300)))
    print('TV and physical readout fee',tv.b,(tv*(2*m)).b,flush=True)
    # Positive mixture of hinge expectations dominates the squared length excess.
    mu=R(0)
    for k in range(55,301):
        a=sqrt(R(55)/k)
        b=0 if k==300 else sqrt(R(55)/(k+1))
        mu+=(a-b)*rr(force.excess(F(k,100)))
    # U,G_pot,f norms at p=48. The active field is bounded by sqrt(123)*.02 times Q energy.
    F48=R('.02')*sqrt(R(123))*R(math.prod(range(123,123+96,2)))**(1/R(48))
    d=1+sqrt(h/2)*(R('57.82')+F48)
    U=[R(math.factorial(24))**(1/R(48))/sqrt(R(q)) for q in (10,19,46)]
    c=list(map(R,('.115','.208','.92')))
    assert all(abs(a)<b+R('1e-37') for a,b in zip(drifts.T.c,c))
    budget=R(0)
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        budget+=c[i]*d*(U[j]*U[k]+U[i]*(U[j]+U[k]+sqrt(2*h)*d))
    p=rr(force.probability(F('.55')))
    pen=iv.exp((r-1)*D)*budget*sqrt(mu/(16*h))*p**(R(1)/2-R(1)/16-1/r)
    print('excess squared, F48, d, budget, single-kernel error',*[float(x.b) for x in (mu,F48,d,budget,pen)],flush=True)
    total=(clip+tv*(2*m))/(4*h)+pen
    assert total<R('1.899925e-6')
    print('normalized total upper',total.b,flush=True)
if __name__=='__main__':price()
