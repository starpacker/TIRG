from fractions import Fraction as F
u=F(".000011508098131048195")
D=F(".000005146726106940499")
x=u*u/D
z=F(3,7)
n=16
ln_upper=2*sum(z**(2*k+1)/F(2*k+1) for k in range(n))+2*z**(2*n+1)/(F(2*n+1)*(1-z*z))
assert F(71218)*x/2 > ln_upper
assert 155444*u*u >= 4*(D-u*u)
print("protected B conditional independent upper: optimal <=71218; explicit witness <=155444")
