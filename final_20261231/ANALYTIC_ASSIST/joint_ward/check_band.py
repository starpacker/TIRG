"""Exact checks of the propagation radii and imaginary-axis thresholds."""
from fractions import Fraction as F
from math import factorial

def check(ok, name):
    if not ok:
        raise ArithmeticError(name)

def exp_bounds(x, n=24):
    terms=[x**j/factorial(j) for j in range(n+1)]
    return sum(terms),sum(terms)+terms[-1]*x/(n+1)/(1-x/(n+2))

def main():
    # pi/4 = arctan(1/2)+arctan(1/3).
    p=4*sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(6) for t in [F(1,2),F(1,3)])
    check(p>F(25,8),'Cauchy tail')
    g2=F('1.0865')
    a=F('.737')
    check(a*a<g2/2,'basepoint')
    check(exp_bounds(F('.612'))[0]>2/g2,'log deficit')
    check(F('.612')+1/exp_bounds(F(1))[0]<1,'off-axis KL')
    for B,L,cut,meas,amp,disc in [
            (4,2,'.65','.36','.075','.047'),
            (8,3,'.99','.53','.053','.013')]:
        cut,meas,amp,disc=map(F,(cut,meas,amp,disc))
        h=F(L-1,L+1)
        m=(a-h)/(1-a*h)
        check(m>0 and m*m>g2/B,'Schwarz radius')
        check(g2>4*L**2*B*exp_bounds(F(L))[1]*disc**2,'disk amplitude')
        check(exp_bounds(2*cut)[1]*g2<B,'boundary gain')
        check(1-F('.306')/cut-F('.16')>meas,'boundary measure')
        check(17*amp**2*exp_bounds(2*cut+1)[1]<1,'boundary amplitude')
    print('PASS: entropy, Schwarz disks, imaginary-axis amplitudes and measures')
if __name__=='__main__':
    main()
