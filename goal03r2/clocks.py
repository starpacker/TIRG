"""Uniform clock certificate for cameras without sign averaging. Exact rational downstream."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import csv,json
root=Path(__file__).resolve().parents[1]
def sqrt(x):return F(isqrt(int(x*10**48))+1,10**24)
m=F('.001771')
sd=sqrt(F('2.413e-7'))
e=F('.422')
# 308 fix and both continuous/discrete stop partitions
assert (root/'research308/fix.txt').read_bytes().replace(bytes(1),b'').find(b'0.42131339')>=0
row=list(csv.reader(open(root/'research340/cost.csv')))[-1]
k,f,b=map(int,row)
assert k==4675 and max(f,b)<15*10**22
extra=F('1.5e-9')+3*F('1.43e-10')
price=lambda n:n*(m+sd*e)+extra
l=price(64);b=l
I=2*l+2*b
print('L B full reverse score bound',*map(float,(l,b,I)))
assert I<F('.506444')
# The orthogonal projection of a reverse increment onto its endpoint need not vanish.
# Scalar Gaussian: X0,X1 iid N(0,1), passive refresh, reverse score X0.
# Tilt X0 by exp(X0-1/2); its mean becomes 1 under the forward tilt.
# Exact discrete version with two independent fair signs and likelihood ratios
# 1+x/2 on the passive first sign x, and 1+t*x on the reversed edge.
passive=sum(F(x,2) for x in [-1,1])
tilted=sum(F(x,2)*(1+F(x,2)) for x in [-1,1])
assert passive==0 and tilted==F(1,2)
print("reverse score mean under passive and terminal tilt",passive,tilted)
# Rigorous downstream log-ratio enclosure, both cameras share only the third mode.
from mpmath import iv
iv.dps=36
a=iv.mpf('.008095102')
u=iv.mpf('.506444')
c=iv.mpf(290900000000)
print('R lower upper',-c-2*iv.log(u),iv.log(a)+2*c)
print('per-scale width',3*c+iv.log(a)+2*iv.log(u))
