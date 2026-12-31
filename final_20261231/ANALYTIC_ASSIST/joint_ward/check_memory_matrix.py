"""Rational two-window witness for the positive-kernel test."""
from fractions import Fraction as F

def check(ok, name):
    if not ok:
        raise ArithmeticError(name)

def main():
    eta=F('1.0865')/5
    # M=((x+1)^2+50)/((x+1)^2+50(x+1)+50), M>eta on the real axis.
    check((50*eta)**2<200*(1-eta)**2,'all one-point tests pass')
    x=(F(1),F(4))
    def M(t):
        h=1/(2*(t+1))+(t+1)/(2*((t+1)**2+100))
        m=((t+1)**2+50)/((t+1)**2+50*(t+1)+50)
        check(h/(1-t*h)==m,'inverse response')
        return m
    # For z=1+10i, (z+1)^2+50=-46+40i, denominator=104+540i.
    check(F(-46*104+40*540,104**2+540**2)<F(".065"),"complex window")
    v=(1,-5)
    H=[[F(v[i]*v[j])/(x[i]+x[j]) for j in range(2)] for i in range(2)]
    K=sum(H[i][j]*(M(x[i])+M(x[j])-2*eta) for i in range(2) for j in range(2))
    check(K < -F('.0761'),'two-point kernel fails')
    check([2*sum(h) for h in H]==[-1,F(17,4)],'combined direction')
    check(-K/(2*eta)>F('.175')>F('.0333')*F(21,4),'signed current')
    check(-K*F('.0105')/eta>F('.00367'),'signed active forcing')
    print('PASS: all positive real diagonal tests and joint two-window deficit')
if __name__=='__main__':
    main()
