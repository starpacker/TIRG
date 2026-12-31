"""Check downstream constants symbolically with exact rationals. No dynamics."""
from fractions import Fraction as R
def f(s):
    return R(str(s))
s = f('.065')
g = 1-s
c = (1-4*s)/6
assert c == R(37,300)
assert 9-6*3*f('.18')**2/s > 0
bound = f('29.55')
p = f('3.0125')
q = R(17,4)
r = f('3.1')
diag1 = bound*c-p
diag2 = bound*g-q-r
assert diag1>0 and diag2>0
assert diag1*diag2>p*q
m = f('11.5')
assert -f('.108')*m*m+f('.468')*m+f('8.8') < 0
C = (9*f('.701')+m/6)/(4*c)+m/(4*g)
assert C < f('19.75')
print('lambda check det =',diag1*diag2-p*q)
print('stationary constant =',C,'< 19.75')
print('Fourier transfer bound <= 39.5, uniform mode <= 19.75')
print('PASS: downstream arithmetic only. R104 hypotheses retained.')
