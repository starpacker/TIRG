from fractions import Fraction as F
# r= ||F||^2/S, y=sqrt(1-.75r)
# value=12(1-y*y)(5*y+4)^2, stationary 10y^2+4y-5=0
a=F('.5348');b=F('.5349')
assert 10*a*a+4*a<5<10*b*b+4*b
K=12*(1-a*a)*(5*b+4)**2
print(float(K))
assert K<382
h=F(5,3);l=1/(3+4/h)
assert (1+1/l)/4==1+1/h
a=25*(1+h)+16*(1+1/h)
b=25*(1+h)-25*(1+l)/4
print(a,b,9*a*a/(4*b))
assert 9*a*a<324*4*b
