"""Rational bounds for pulse energy and time-ordered sign change."""
from pathlib import Path
import sys
from math import factorial
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'joint_flow'))
from check_centered import ROWS as CENTER, F, check, A2
from check_disk import ROWS as DISK

def main():
    for row in DISK:
        check(0<F(row[2])<=F('1.02'),'disk multiplier')
    check(F('1.02')*F('.234')/2<F('.12'),'residual price')
    # 3/4 - x/2 >= sqrt(.12-.0575 x^2), 0<=x<=1
    check(2*(F(1,4)+F('.0575'))<F('.75'),'squared difference decreasing')
    check(F(1,16)==F('.12')-F('.0575'),'endpoint')
    ex=sum(F(5**i,factorial(i)) for i in range(20))
    check(ex>148 and F('.75')**2/(2*ex**2)<F('.0036')**2,'tail')
    for row,beta,lo,L,peak,amount in [
            (CENTER[0],'.234','.19','.067','.063','.04'),
            (CENTER[1],'.15625','.12','.092','.088','.065')]:
        t,B,la,th,f,l=map(F,row[:6])
        check(t==F(beta),'correct mass row')
        s=F(1,4)
        p=(1-s)*(9-6*A2*(1-s)/s)+s*min((1-s)*t,F(lo))
        W=l*(t+p*th**2/(1-2*th))/2
        check((F('.0105')+W*(B-2))/2>F(L),'positive discounted step')
        check(F(L)-F('.0036')>F(peak),'positive unweighted peak')
        check((F(peak)-F(amount))**2>F('.75')**2*F('.0009'),'two separated intervals')
    print('PASS: unweighted energy and signed integrated response thresholds')
if __name__=='__main__':
    main()
