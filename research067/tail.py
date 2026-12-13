from fractions import Fraction as Q
from math import factorial
def expmin(x):return sum(x**i/factorial(i) for i in range(60))
def score(x):return 1+5*x+Q('.002')*x*x+Q('.0005')*x**3
r=Q(60)
assert 2+r+Q('.1')*r*r+Q('.001')*r**3<Q('.0001')*r**4
x=Q(24)
assert Q('.041')*x**4-Q('1e-10')*x**3-2*x>Q('.04')*x**4
assert Q('2e-18')*112*1000**2+112*Q('3e-10')<Q('.001')
# extreme maximum gives residual distance >= M^3/7000
m=Q(1000)
assert (Q(1,12)-Q('1e-10'))/500-Q('1e-10')/(500*m)-2/m**2-1/(500*m**3)>Q(1,7000)
assert 250/Q(7000)**2>112*Q('2e-18')
# shell radius M in [r,r+1]
assert expmin(7)>32*25
assert 112*8+64*score(25)+113*7<Q('.032')*x**4
assert Q('.007')*24**4>2300
assert Q('.007')*4*24**3>1
# rejected candidates when all states confined
assert (4+500*x+Q('1e-10')*x*x+Q('.084')*x**3)/500<27
assert 250*21**2-112*9-64*score(24)-113*7>50000
print('tail mass < exp(-2299)')
