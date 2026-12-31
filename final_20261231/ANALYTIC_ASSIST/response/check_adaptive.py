"""Conservative rational checks only; no field integration."""
from fractions import Fraction as Q
h=Q(1,10000)
d=Q(1,1000)
a=Q(312,1000)
assert a*a>Q(972,10000)
assert Q(47,440)>Q(32,100)**2
exp_upper=1/(1-Q(468,1000)*h)
A=(1+Q(468,1000)*h*exp_upper)/2
root15=Q(8663,100000)
root80=Q(6325,100000)
assert root15**2>15*A*d and root80**2>80*A*h
assert Q(9219,10000)**2<Q(85,100)
err=Q(9234,1000)*h*exp_upper/Q(9219,10000)+root15/6+2*a*root80
assert err<Q(56,1000)
assert Q(32,100)-err>Q(1,4)
C=Q(8,3)*(exp_upper-1)/Q(468,1000)
assert C<Q(27,100000)
assert 4*h*Q(44,10)*C+4*h*h*Q(44,10)<d/4
assert 1-Q(5,10)>0 and 1+Q(30,10)-3>0
assert Q(2*2,2+1)==Q(4,3)
assert Q(2*3,3+1)==Q(3,2)
print("overlap error upper",float(err))
print("conditional Poincare C upper",float(C))
print("PASS")
