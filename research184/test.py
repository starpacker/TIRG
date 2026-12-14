from fractions import Fraction as F
from pathlib import Path
import numpy as np
v=np.load(Path(__file__).resolve().parents[1]/'out/steady/anchor.npz')['var']
up=list(map(F,['.000748','.000439','.000224']))
assert all(0<x<float(y) for x,y in zip(v,up))
g=F(1,50)
m=F(7,8)
d2=F(10,256)
eff=sum(2*y*y/(u*(1/F(q)+u/5)) for u,q,y in zip(up,[10,19,46],[66,94,57]))
c=2*m*m*g**4*d2*eff
print(float(eff),float(c))
# two-sided symmetry mock, Gaussian hidden common mean X, random slope sign and curvature
# y_i=X*(1+Z*t_i^2/2)+sign*F*t_i+eps_i; Gaussian slope instead of sign
from mpmath import mp
mp.dps=55
n=5
x=mp.mpf('.31')
y=mp.mpf('.81')
z=mp.mpf('-.7')
r=mp.matrix([mp.mpf(12+i)/16 for i in range(n)])
d=r-mp.matrix([mp.mpf(7)/8]*n)
a=x*z+y*y
expected=2*(mp.mpf(7)/8)**2*(d.T*d)[0]*a*a/(x+mp.mpf(1)/n)
for h in ['.1','.01','.001','.0001','.00001']:
 t=mp.mpf(h)
 b=mp.matrix([1+z*t*t*u*u/2 for u in r])
 p=mp.eye(n)+x*b*b.T+y*y*t*t*r*r.T
 q=mp.matrix([[p[n-1-i,n-1-j] for i in range(n)] for j in range(n)])
 s=q**-1*p
 val=(sum(s[i,i] for i in range(n))-n)/2/t**4
 print(h,mp.nstr(val,15),mp.nstr(expected,15))
assert abs(val/expected-1)<mp.mpf('1e-8')
