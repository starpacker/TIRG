from fractions import Fraction as F
from math import factorial
R=1200;h=F('.001')
# arrival or departure
assert h/6-F('.00574')/540-F(3,540**2)>h/8
for radius,ratio,gamma in [(1080,F('.5'),F('.000004')),(3600,F('.9'),F('.000002'))]:
 r=ratio;u=F(1,radius)
 loss=(h/6-(1+r)*u**2)**2/(4*h)-41*r*r*u**4-F(45,24)*r**4*u**2-F('2.87')*r**2*((1+r+82*h*r)*u**3+h*F('7.5')*r**3*u)-250*u**4
 print('far',float(loss))
 assert loss>gamma
assert h*R**2/(256*64)>F('.08')
assert 4*F('.000004')*16>F(1,64000)
assert F('.000004')*64>F(1,64000)
for k,v,target in [(2,F('.45'),F('.197')),(2,F('.7'),F('.228')),(0,F(2),F('.378'))]:
 L=h/48-F('.00856')/R-F(1 if k else 3,2*R**2)
 assert L>0
 m=(F('.0009')+F(k,R))**2/(4*L)
 assert (1+v+m)/8<target
assert h*F('.45')**6*R**2/256>F('.04')
assert h*F('.7')**6*R**2/256>F('.6')
# positive two-ball construction
s=F(R);a=F('.42');b=F('.8');eps=F('1e-10')
C=a**3/6+a*b*b/2;D=a*a*b/2+b**3/4
assert C*C+D*D<F('.247')**2 and a*a+b*b<F(1)
assert h*F('.247')+F('2.1')/s**2+F('.07')*eps/s<h*F('.249')
assert (41*F('1.01')**2/s**2+(a**4+6*a*a*b*b+F('1.5')*b**4)/24+F('1e-9'))/s**2+h*F('.249')**2/4<F(1,64000)
gain=F('.01')*(81*b*b*C*h-81*b*b*F('2.1')/R**2-81*b*b*F('.07')*eps/R-580*eps/R*h*F('.249'))-F('1e-7')*53**2/R
assert gain>F('.000075')
assert F('.954')**2+a*a+b*b<2
assert F('.0625')+F(23+500)/s**2-F('.954')/8+8*eps/s<-F('.056')
assert gain-F('.02')*eps>F('.000074')
assert F('.055')+F('.000074')*R>F('.14')
# joint witness
k=120*10**12;n=40*10**12;L=10**12
def expmin(z):return sum(F(z)**i/factorial(i) for i in range(90))
def B(s):return F(s**6,64000)
assert F('.45')**2*(1-F(9*R**2,4*L))/5>F('.04')
assert F('.08')*n>(F('.317')-F('.136'))*1800**4+100
assert F(8)*9<expmin(5) and F(8)*4<expmin(4)
assert 4*k-B(1800)+F('.317')*1800**4<-100
assert 5*k-B(2400)+F('.317')*2400**4<-100
assert expmin(17)>F(32*L,R**2) and expmin(14)>1+F(4*L,5*R**2)
cap=17*k+14*2*n
assert h*F('.9')**6*3600**6/256>cap+1000
assert F('.000002')*3600**6>cap+1000
p=F('.8')
assert 2*F('1.09')**2*(1-F(1308**2,4*L))-1>sum(p**(2*i)/factorial(2*i) for i in range(10))+2*p**20/factorial(20)
assert p*k>B(1320)+100 and 2*cap+100<64*10**14
print('cap',cap,'log inverse KL budget',2*cap+100)
assert (41*F('1.01')**2/s**2+(a**4+6*a*a*b*b+F('1.5')*b**4)/24+F('1e-9')+F('.056'))/s**2+h*F('.249')**2/4<F(1,64000)
