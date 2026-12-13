from fractions import Fraction as F
R=F(1,20)
assert F(3,2)-9*R>1
assert 2-8*R>1 and 2-12*R>1 and F(3,2)-5*R>1
assert F(1,2)-F(1,6)-3*R>0
assert 2*F(1,6)>4*R
assert F(1,2)-R>3*R
print('uniform remainder powers checked')
