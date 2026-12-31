"""Exact bounds for deterministic low-input Schur. No physical data."""
from fractions import Fraction as F
a2=F('.0972');s=F('.24');kc=F('.85');beta=F('.234')
ds=9-6*a2/s
lam=ds*kc**2-beta
den=F('.871')*lam
assert F('.871')**2<1-s and den>F('3.93')
r0=F('1.04');d0=F('12.5');sl=F('3.5')
xmin,xmax=F('.589'),F('.590');ym=F('.442')
assert xmin**2<d0/36<xmax**2
assert ym**2>2*a2
# Concavity of sqrt(d0+sl dr)/6 => slope at dr=0 = sl/(12 sqrt(d0)).
assert (F('.083')*12)**2*d0>sl**2
ratio=1+ym/xmin
assert ratio+1/ratio < F('2.4')
base=F('.348')+xmax*ym
sr=sl/36+F('.083')*ym
sk=F('1.2')*(2*a2/3)
assert d0/36<F('.348')
margin=r0/6-base/den
assert margin>F('.018')
assert sr/den < F(1,6) and sk/den < 9
print('ds, lam, denominator lower:',float(ds),float(lam),float(den))
print('deterministic Schur lower at worst mass:',float(margin),'+',float(F(1,6)-sr/den),'*(r-1.04) +',float(9-sk/den),'*k_squared')
print('PASS: every fixed deterministic low Fourier row has real Schur margin > .018 for beta<=.234 and Re z>=0.')
