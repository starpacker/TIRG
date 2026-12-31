"""Exact algebra checks on modulation, shell extension, half-time constants."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'joint_flow'))
from check_centered import ROWS
from check_residual import A2,check

def main():
    lo={'.234':'.19','.19':'.15625','.15625':'.12','.12':'.1',
        '.1':'.06','.06':'.03','.03':'0'}
    for row in ROWS:
        hi,B,la,th,f,L=map(F,row[:6])
        s=F(1,4)
        p=(1-s)*(9-6*A2*(1-s)/s)+s*min((1-s)*hi,F(lo[row[0]]))
        alpha=th**2/(1-2*th)
        h=6*L*F(1,8)*f-3*(1-la)*th-L/2
        check(h+L*s*F(1,100)/2<0,'source has negative sign after displacement')
        b=B+F('.0105')/(L*(hi+p*alpha)/2)
        check(b>=(F('8.36') if hi<=F('.15625') else F('4.16')),'low-mode limit')
        # On the added annulus the score remainder vanishes identically.
        for j in range(22):
            k=F(100+j,100)
            extra=(k-th)**2/(k+alpha)-(1-2*th)
            check(extra==k*(k-1)/(k+alpha) and extra<=k-1,'additional shell')
    for B,j,e,l,d in [('4.16','.199','.254','2.773','.7596'),('8.36','.288','.327','5.573','.8803')]:
        B=F(B)
        check((F(1,2)-F(j))**2*B>F(3,8),'half lag current')
        check((F(1,2)-F(e))**2*B>F(1,4),'forecast current')
        check(2*B/3>F(l) and 1-1/B>F(d),'clock and pulse')
    print('PASS: shifted frequencies, current and clock bounds')
if __name__=='__main__':
    main()
