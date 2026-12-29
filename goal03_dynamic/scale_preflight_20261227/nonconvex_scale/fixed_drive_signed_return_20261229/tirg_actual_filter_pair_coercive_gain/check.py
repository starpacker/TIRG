from fractions import Fraction as F
theta=F(1,4)
a=-2+2*(1-theta)*9
loss=F(2500,9)*theta**2/4
assert a==F(23,2) and loss==F(625,144) and a-loss==F(1031,144)>7
assert 4*theta**2/F('.0012')==F(625,3)
print("exact positive coefficient",a-loss,"gain cost per R",F(625,3))
