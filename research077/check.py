from fractions import Fraction as F
# squared tilted likelihood up to upper barrier U is exp(2 clock)
# shell [r,2r), passive Cauchy cost 1/192, active cost 2*9/c
c=8192
assert F(287**2,10000)<9
assert F(2*9,c)+F(1,400)<F(1,192)
assert F(1,48)*2==F(1,24)
assert 64*F(1,1000)*c<525
# passive f chosen exp(norm^4/96)
assert F(2,96)<F(1,24)
print('c',c,'shell decay',float(F(1,192)-F(18,c)))
