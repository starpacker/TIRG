"""Static residual cone identities. Rational checks only."""
from fractions import Fraction as Q
from itertools import product


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


for b, lo in ((Q('3.06'), Q('1.090')), (Q('5.65'), Q('1.631'))):
    check(b*(4-lo)**2 > (4+lo)**2, 'static threshold')

# Gradient space dim 2, e=(1,0), M=(1,m), skew mappable direction d=(0,k).
# Avoid roots by leaving u/chi unnormalized.
count = 0
for k,m,l in product((Q(-3),Q(-2,3),Q(0),Q(2)), (Q(0),Q(1,2),Q(-4),Q(1)),
                     (Q(1,3),Q(1),Q(5,2))):
    r = (1-k*m)/(1+k**2)
    y = (k+m)/(1+k**2)
    n2 = r*r+y*y
    check(r+m*y==n2 and r+k*y==1,'two Poisson projections')
    c = l+1/l
    h = l*m+k/l
    check(c*r+h*y == l*n2+1/l,'product')
    check((c*r+h*y)**2>=4*n2,'normalized inequality')
    count+=1
print(f'PASS: two static residual cone thresholds, {count} rational operator checks.')
