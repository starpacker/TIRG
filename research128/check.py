from fractions import Fraction as F
from math import factorial
R=750;h=F('.001')
u=F(1,450)
def radial(r):return (h/6-F('.00574')/r-F(3,r*r))**2/(4*h)
assert h/6-F('.00574')/225-F(3,225**2)>0
assert h/6-F('.00574')/750-F(3,750**2)>h/8
for radius,ratio,gamma in [(750,F(".6"),F(".000003")),(450,F('.5'),F('.000004')),(2250,F('.9'),F('.000001'))]:
 r=ratio;u=F(1,radius)
 loss=(h/6-(1+r)*u**2)**2/(4*h)-41*r*r*u**4-F(45,24)*r**4*u**2-F('2.87')*r**2*((1+r+82*h*r)*u**3+h*F('7.5')*r**3*u)-250*u**4
 print('far',float(loss))
 assert loss>gamma
assert radial(450)*R**2*F(".6")**6>F('.08')
L=h/48-F('.00628')/R-F(1,2*R**2)
def first(v,k):return (1+v+(F('.0009')+F(k,R))**2/(4*L))/8
assert L>F(1,R**2) and (3+F('.0009')**2/(4*(L-F(1,R**2))))/8<F('.379')
assert 156**2+272**2<314**2
assert first(F('.08'),2)<F('.17')
costs=[first(F('.30'),0)]
for i in range(300,800):
 z=F(i,1000)
 costs.append(first(z+F('.001'),0)-radial(z*R)*z**6*R**2)
print(float(max(costs)))
assert max(costs)<F('.171')
assert F('.379')-radial(600)*F('.8')**6*R**2<F('.171')
s=F(R);a=F('.42');b=F('.8');eps=F('1e-10')
C=a**3/6+a*b*b/2;D=a*a*b/2+b**3/4
assert C*C+D*D<F('.247')**2 and a*a+b*b<1
assert h*h*F('.247')**2+2/s**4<(h*F('.248')-F('.07')*eps/s)**2
assert (41*F('1.01')**2/s**2+(a**4+6*a*a*b*b+F('1.5')*b**4)/24+F('1e-9'))/s**2+h*F('.248')**2/4<F(1,64000)
gain=F('.01')*(81*b*b*C*h-81*b*b*F('.42')/R**2-81*b*b*F('.07')*eps/R-580*eps/R*h*F('.248'))-F('1e-7')*53**2/R
assert gain>F('.000075')
assert F('.954')**2+a*a+b*b<2
assert F('.0625')+F(23+500)/s**2-F('.954')/8+8*eps/s<-F('.0558')
assert gain-F('.02')*eps>F('.000074')
assert (41*F('1.01')**2/s**2+(a**4+6*a*a*b*b+F('1.5')*b**4)/24+F('1e-9')+F('.0558'))/s**2+h*F('.248')**2/4<F(1,64000)
k=57*10**11;n=15*10**11;L=65*10**8
def expmin(z):return sum(F(z)**i/factorial(i) for i in range(90))
def coshup(p):return sum(p**(2*i)/factorial(2*i) for i in range(10))+2*p**20/factorial(20)
def B(s):return F(s**6,64000)
c=F('.00635')
assert F('.08')**2*(1-F(9*R**2,4*L))>c
assert 1+2*c/(9-c)>coshup(F('.05'))
assert F('.10')*n>F('.208')*900**4+100
assert F('.055')+F('.000074')*R>F('.110')
assert 2*F('1.09')**2*(1-F(825**2,4*L))-1>coshup(F('.836'))
assert F('.836')*k>B(818)+100
for x in range(900,2250,15):
 a=F(5,4)+F(41,10000)*(x+15-900)
 # acosh derivative at 900 < .0041 after multiplying by two
 assert a*k-B(x)+F('.318')*x**4<-100
assert 2*F(900**2,R**2)-1 < 1+F('1.25')**2/2+F('1.25')**4/24
assert F(4,900**2-R**2)<F('.0041')**2
assert expmin(13)>F(32*L,R**2) and expmin(11)>3+(4*c+F(16*L,R**2))/(9-c)
cap=13*k+11*2*n
assert h*F('.9')**6*2250**6/256>cap+1000
assert F('.000001')*2250**6>cap+1000
assert 2*cap+100<215*10**12
assert F('.001')*k/L<F('.9')
j=F(2*eps**2,R**2)/(9-c)
assert 4*n*j<F('.01')*F('.05')
print('cap',cap,'log inverse KL budget',2*cap+100)




