from fractions import Fraction as F
from math import factorial
R=840;h=F('.001')
u=F(1,504)
def radial(r):return (h/6-F('.00574')/r-F(3,r*r))**2/(4*h)
assert h/6-F('.00574')/252-F(3,252**2)>0
assert h/6-F('.00574')/840-F(3,840**2)>h/8
for radius,ratio,gamma in [(840,F(".6"),F(".000003")),(504,F('.5'),F('.000004')),(2520,F('.9'),F('.0000015'))]:
 r=ratio;u=F(1,radius)
 loss=(h/6-(1+r)*u**2)**2/(4*h)-41*r*r*u**4-F(45,24)*r**4*u**2-F('2.87')*r**2*((1+r+82*h*r)*u**3+h*F('7.5')*r**3*u)-250*u**4
 print('far',float(loss))
 assert loss>gamma
assert radial(504)*R**2*F(".6")**6>F('.08')
L=h/48-F('.00856')/R-F(1,2*R**2)
def first(v,k):return (1+v+(F('.0009')+F(k,R))**2/(4*L))/8
assert L>F(1,R**2) and (3+F('.0009')**2/(4*(L-F(1,R**2))))/8<F('.379')
assert first(F('.15'),2)<F('.178')
costs=[first(F('.30'),0)]
for i in range(30,70):
 z=F(i,100)
 costs.append(first(z+F('.01'),0)-min(radial(z*R),F('.000004')*64)*z**6*R**2)
assert F('.379')-radial(588)*F('.7')**6*R**2<F('.171')
print('second',float(max(costs)))
assert max(costs)<F('.171')
s=F(R);a=F('.42');b=F('.8');eps=F('1e-10')
C=a**3/6+a*b*b/2;D=a*a*b/2+b**3/4
assert C*C+D*D<F('.247')**2 and a*a+b*b<1
assert h*h*F('.247')**2+2/s**4<(h*F('.248')-F('.07')*eps/s)**2
assert (41*F('1.01')**2/s**2+(a**4+6*a*a*b*b+F('1.5')*b**4)/24+F('1e-9'))/s**2+h*F('.248')**2/4<F(1,64000)
gain=F('.01')*(81*b*b*C*h-81*b*b*F('.42')/R**2-81*b*b*F('.07')*eps/R-580*eps/R*h*F('.248'))-F('1e-7')*53**2/R
assert gain>F('.000075')
assert F('.954')**2+a*a+b*b<2
assert F('.0625')+F(23+500)/s**2-F('.954')/8+8*eps/s<-F('.056')
assert gain-F('.02')*eps>F('.000074')
assert (41*F('1.01')**2/s**2+(a**4+6*a*a*b*b+F('1.5')*b**4)/24+F('1e-9')+F('.056'))/s**2+h*F('.248')**2/4<F(1,64000)
k=14*10**12;n=4*10**12;L=2*10**10
def expmin(z):return sum(F(z)**i/factorial(i) for i in range(90))
def coshup(p):return sum(p**(2*i)/factorial(2*i) for i in range(10))+2*p**20/factorial(20)
def B(s):return F(s**6,64000)
c=F('.0224')
assert F('.15')**2*(1-F(9*R**2,4*L))>c
assert 1+2*c/(9-c)>coshup(F('.09'))
assert F('.18')*n>(F('.318')-F('.116'))*1260**4+100
assert F('.055')+F('.000074')*R>F('.117')
assert F(8)*9<expmin(5) and F(8)*4<expmin(4)
assert 4*k-B(1260)+F('.318')*1260**4<-100
assert 5*k-B(1680)+F('.318')*1680**4<-100
assert expmin(14)>F(32*L,R**2) and expmin(12)>3+(4*c+F(16*L,R**2))/(9-c)
cap=14*k+12*2*n
assert h*F('.9')**6*2520**6/256>cap+1000
assert F('.0000015')*2520**6>cap+1000
assert 2*F('1.09')**2*(1-F(916**2,4*L))-1>coshup(F('.8'))
assert F('.8')*k>B(924)+100 and 2*cap+100<585*10**12
assert F('.001')*k/L<F('.71')
j=F(2*eps**2,R**2)/(9-c)
assert 4*n*j<F('.01')*F('.09')
print('cap',cap,'log inverse KL budget',2*cap+100)
