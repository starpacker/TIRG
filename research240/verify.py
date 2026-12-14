from fractions import Fraction as Q
from math import isqrt
h=Q('.001')
R=280
def d(r):return (Q('.000165')-Q('3.1')/r**2)**2/Q('.004')
for a,L,c0,c1 in [(Q(2,3),210,'3.4e-6','2.3e-6'),(Q(2,3),420,'5e-6','4e-6'),(Q(1,2),300,'5e-6','4e-6'),(Q('.9'),280,'4.5e-6','3.2e-6')]:
 D=Q(c0)
 assert (h/6-(1+a)/L**2)**2/(4*h)-a*Q('.000142')/(4*h*L**2)-(250*a*(1+a)+41*a*a)/L**4>D
 assert D-Q('5.74')*a*a*Q('.000071')/L-Q(250,L**4)>Q(c1)
assert d(252)*Q('.9')**6*R**2>Q('.08')
assert Q('2.3e-6')*Q('1.5')**6>Q(1,64000)
assert d(280)*64>Q(1,64000)
c=Q('.02')*Q('1.415')*81/R
assert Q('.25')-Q('.30')*Q('4.744')/6>c
m=[];n=[]
for i in range(1733):
 z=Q(i,1000);p=z+h
 r=Q(isqrt(int(10**16*(1+p*p)))+1,10**8)
 U=(1+z*z)**2+max(0,1-z*z)**2/2
 n.append(Q('.00099')*140**2*(U/r/6-Q('.25'))-Q('2.6')*r+Q('2.65'))
 if i<300:continue
 U=max(U,Q('1.5')+(1+2*(Q('.5')-6*c)**2)*z**2)
 m.append(h*R**2*(U/r/6-Q('.25'))-h*R*(Q('.9')*p+Q('3.12')*p*p+Q('5.44')*p**3)-Q('1.05')*(r-1)-Q('1.5')*p)
print('margins',float(min(m)),float(min(n)))
assert min(m)>0 and min(n)>0
def cost(t):
 return max(0,Q('.0002475')-Q('2.65')/t**2)**2/Q('.004')
assert cost(280)*280**2>Q(3,8)
v=max((Q(i+1,1000)-Q(140,s+1))/8-cost(Q(i*s,1000))*Q(i,1000)**6*s**2 for i in range(400,1000) for s in range(280,350))
print('second',float(v))
assert v<Q('.0017')
a=Q('.364');b=Q('.582')
def co(u):
 return a**3/6+a*(b*b+u*u)/2,b*(a*a+u*u)/2+b**3/4,u*(a*a+b*b)/2+u**3/4
m=[];n=[]
for s in range(280,350):
 t=s+1
 u=Q(140,s);w=Q(140,t)
 C,D,E=co(u)
 f=81*b*b+45*w*w
 gain=Q('.01')*f*(h*co(w)[0]*s-a/s)-Q('1e-7')*40**2
 U=a**4+6*a*a*(b*b+u*u)+Q('1.5')*(b**4+u**4)+6*b*b*u*u
 assert h*co(w)[2]>(1+Q('.954')*u)/s**2
 J=(h*C-Q('.999')*a/t**2)**2+(h*D-Q('.918')*b/t**2)**2+(h*E-(1+Q('.954')*w)/t**2)**2
 forward=(Q(1,64000)-J/Q('.004'))*s*s-U/24-Q(42,s**2)
 m.append(gain+forward-(Q('.954')+u)/8+Q('.0625'))
 n.append(gain-(23+250*((Q('.954')+u)**2+a*a+b*b))/s**2)
print('positive',float(min(m)),float(min(n)))
assert min(m+n)>Q('.0031')

