from fractions import Fraction as Q
from math import isqrt,factorial
h=Q(1,1000)
R=400
def d(r):
 q=Q('.000165')-Q('3.1')/r**2
 assert q>0
 return q*q/(4*h)
for a,L in [(Q(2,3),600),(Q(1,2),300),(Q('.8'),400),(Q('.9'),1200)]:
 D=Q('.000005')
 assert (h/6-(1+a)/L**2)**2/(4*h)-a*Q('.000142')/(4*h*L**2)-(250*a*(1+a)+41*a*a)/L**4>D
 assert D-Q('5.74')*a*a*Q('.000071')/L-Q(250,L**4)>Q('.000004')
assert d(320)*Q('.8')**6*R**2>Q('.08')
assert Q('.25')-Q('.30')*Q('4.744')/6>Q('.02')*Q('1.415')*81/R
m=[]
for i in range(300,1733):
 z=Q(i,1000);p=z+h
 r=Q(isqrt(int(10**16*(1+p*p)))+1,10**8)
 U=1+2*z*z+z**4+max(0,1-z*z)**2/2
 m.append(h*R**2*(U/r/6-Q('.25'))-h*R*(Q('.9')*p+Q('3.12')*p*p+Q('5.44')*p**3)-Q('1.05')*(r-1)-Q('1.5')*p)
print('radial margin',float(min(m)))
assert min(m)>0
m=[]
for s in range(400,500,5):
 for i in range(420,1000):
  z=Q(i,1000)
  m.append((z+h-Q(176,s+5))/8-d(z*s)*z**6*s**2)
assert d(R)*R**2>Q(3,8)
print('second move',float(max(m)))
assert max(m)<Q('.010')
a=Q('.36');b=Q('.62');u=Q('.44')
C=a**3/6+a*(b*b+u*u)/2
D=b*(a*a+u*u)/2+b**3/4
E=u*(a*a+b*b)/2+u**3/4
U=a**4+6*a*a*(b*b+u*u)+Q('1.5')*(b**4+u**4)+6*b*b*u*u
assert C*C+D*D+E*E<Q('.237')**2
assert (Q('.25')**2-Q('.2371')**2)*h*R**2/4-U/24-Q(42,R**2)>Q('.18')
gain=Q('.01')*(81*b*b+45*Q('.352')**2)*(h*C*R-a/R)-Q('1e-7')*40**2
cost=(23+250*((Q('.954')+u)**2+a*a+b*b))/R**2
print('positive margin',float(gain-cost))
assert gain-cost>Q('.0116')
k=132*10**9;n=300*10**9;L=180*10**6
def B(s):return Q(s**6,64000)
def up(p):return sum(p**(2*i)/factorial(2*i) for i in range(10))+2*p**20/factorial(20)
c=Q('.0063');A=Q('3.44')**2
assert Q('.08')**2*(1-A*R**2/(4*L))>c
assert 1+2*c/(A-c)>up(Q('.046'))
assert Q('.092')*n>Q('.44')*500**4+100
assert 2*Q(436,R)**2*(1-Q(436**2,4*L))-1>up(Q('.836'))
assert Q('.836')*k>B(436)+100
for x in range(500,1200,5):
 assert (Q('1.387')+Q('.00667')*(x+5-500))*k-B(x)+Q('.44')*x**4<-100
def expmin(z):return sum(Q(z)**i/factorial(i) for i in range(80))
assert expmin(11)>Q(32*L,R**2) and expmin(8)>3+(4*c+Q(16*L,R**2))/(A-c)
cap=11*k+16*n
assert min(d(1080)*1080**6,Q('.000004')*1200**6)>cap+1000
assert Q('.000224')*2*n/L<Q('.75')
print('cap',cap,2*cap+100)
