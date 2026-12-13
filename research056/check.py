from fractions import Fraction as F
from math import factorial
R=8000
h=F(1,1000)
a=F('.45');b=F('.72')
c=a**3/6+a*b*b/2
d=a*a*b/2+b**3/4
u=81*b*b
print(*map(float,(c,d,c*c+d*d,u,c*u)))
assert c*c+d*d<F('.22')**2 and u*c>F('5.5')
assert F("12.2")*82**2<287**2 and 45<F('6.71')**2 and 123<12**2
# x=e t+v. |<x,F>| <=45 t? w + c2 t w? + c3 w?
assert F(3,2)*(81+F(45,2))<=156
assert 81*F('6.71')/2<272
assert h*R**2/48-h*F('.02')*(156+544)*R-F(3,2)>1000
assert (h*F('.9'))**2*R**2/(4*1000)<F('.02')
assert h*R**2/4>4
assert h*(F(1,6)-F('5.74')/R)-F(3,R**2)>h/8
R=4000
# far y, l>2r and l>2R
assert h/6-F(3,2*(2*R)**2)>h/7
# bound J, H and retain -250 l?
cost=F(41,16*R**2*4*R**2)+F(45,24*16*(2*R)**2)
cost+=F('2.87')/4*(F(16,10)/(2*R)**3+h*F('7.5')/(8*2*R))
assert F(45,6)==F('7.5')
print('far',float(cost))
assert h/196-cost-F(250,(2*R)**4)>F('.000004')
assert h*(F(1,6)-F('5.74')/R)-F(3,R**2)>h/8
R=8000
# perturbations: norm <=eps, fields and segment norms <=1.01 s
eps=F('1e-10')
assert F(123,2)*F('1.01')**2<64
assert 287*F('2.01')<580
assert F('.22')*h+F('2.1')/R**2+F('.07')*eps/R<h*F('.23')
assert (F(41)*F('1.01')**2/R**2+F(45,24)*F('1.01')**4)/R**2+h*F('.23')**2/4<F(1,64000)
# reverse cross and errors
assert F('.954')**2+a*a+b*b<2
assert F('.0625')+F(23,R**2)+8*eps*R-F('.954')/8+500/R**2+F('.14')*eps*R<F('.01')*eps*R+F('.00001')*R
# uniform coefficient: divide errors by s^5, retain negative s^4
assert F('.0625')+F(23+500,R**2)-F('.954')/8<0
assert F('.065')*eps+F(2, R*R)*eps < F('.07')*eps
assert (h/4+F(2,R**2)+F('.07')*eps/R)*F('.07')/(2*h)<F('.02')
# |H variation| <= 8 eps s^3; J via Cauchy
gain=F('.01')*(u*c*h-u*F('2.1')/R**2-u*F('.07')*eps/R-580*eps/R*h*F('.23'))-F('1e-7')*43**2/R
print('gain',float(gain))
assert gain-F('.02')*eps-8*eps/R**2>F('.000054')
assert F('.000054')*R>F('.38')+F(20000,R**4)
assert F(1,64000)*R**2>19
# Chebyshev deconvolution
k=10**19
x=F(R*R,2*k)
def explow(v):return sum(v**i/factorial(i) for i in range(140))
assert explow(30)>16/x
u=F('.8')
assert 2*F('1.09')**2*(1-F('1.09')**2*x/2)-1>sum(u**(2*i)/factorial(2*i) for i in range(10))+2*u**20/factorial(20)
assert u*k-(F('1.10')*R)**6/64000>100
assert 60*k+10<61*10**19
