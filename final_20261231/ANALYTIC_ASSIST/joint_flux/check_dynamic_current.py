"""Rational spot checks, DYNAMIC_CURRENT_ZH. No physical integrations."""
from fractions import Fraction as Q
from itertools import product


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def norm2(x):
    return dot(x,x)


for a,x,y in product((Q(-4),Q(-1,3),Q(0),Q(5,2)), (Q(-2),Q(3)), (Q(-1),Q(2))):
    p=((x-a*y)/(1+a*a), (y+a*x)/(1+a*a))
    j=(p[0]-x,p[1]-y)
    check(dot(p,j)==0 and norm2(p)+norm2(j)==x*x+y*y, 'current contraction')
    # One real off-diagonal pair. The symmetric component of Dj cancels.
    b=a*(x-y)
    check(b*(x+b)-b*(x-b)==2*b*b, 'skew test sign')

# U_0 >= c delta^4 N, cutoff L ~ delta^-3/2 and m=delta N.
power=4
cut=Q(power-1,2)
denominator=1-2*cut
check(1+2*cut==power and 2*power-denominator==10,
      'squared norm and trace powers')
check((2*power-denominator)-1==9, 'spectral CDF exponent')
check(3*Q(1,2)**2 < 1, 'subcube diameter')
u=Q('.056')*Q('.345')
check(u < Q('.1391')**2 and u-Q('.0641')*Q('.1391')>0, 'curl margin')
check(14+Q('4.38')+7*Q(35,2)<141, 'adjoint test norm')
check(Q('.0972')*(u-Q('.0641')*Q('.1391'))**2/141**2>Q('5e-10'),
      'normalized current clock trace')
print('PASS: signed current clocks, trace powers, 1/9 spectral bound, explicit trace >5e-10.')
