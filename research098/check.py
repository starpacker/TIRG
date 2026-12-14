from fractions import Fraction as F
import numpy as np
from pathlib import Path
v=np.load(Path(__file__).resolve().parents[1]/'out/steady/anchor.npz')['var']
print(v)
assert np.min(v)>.000223 and F(5,1)/F('.000223')<150**2
h=F('.001')
for L,a in [(420,F('.6')),(504,F('.5'))]:
 u=F(1,L)
 gamma=(h/6-(1+a)*u*u)**2/(4*h)-41*a*a*u**4-F(45,24)*a**4*u*u-F('2.87')*a*a*((1+a+F('.082')*a)*u**3+h*F('7.5')*a**3*u)-250*u**4
 print('far',gamma,float(gamma))
 assert gamma>F('.0000008')
def decay(x):
 r=F('.6')*x
 u=h/6-F('.00574')/r-3/r**2
 assert u>0
 return min(F('.0000008'),F('.6')**6*u*u/(4*h))*x*x
print('arrival',*[float(decay(x)) for x in [420,588,840]])
assert decay(420)>F('.007')
assert decay(588)>F('.042')
assert decay(840)>F('.042')
assert (F('.26')**2+(F(150,840)*F('.51'))**2)/2<F('.0381')
assert (F('.26')-F(150,840)*F('.7'))**2/4>F('.0045')
