from fractions import Fraction as Q
from math import factorial
def ex(x):return sum(Q(x)**i/factorial(i) for i in range(60))
k=125*10**9
n=42*10**9
A=1376**2
v=Q('.000224')
a=2*k
b=4*n+2
R=400
s1=60000000
s2=29000000
assert v*s1**2>3*a and v*s2**2>b
assert ex(1)>Q('2.718')
def lnup(x):
 for j in range(1,1100):
  if ex(Q(j,100))>x:return Q(j,100)
 raise ValueError
base=k*lnup(3+4*a*v/3/(Q('2.718')*R**2))
far=k*lnup(3+4*Q(1200,R)**2)
print('F',int(base))
for i in range(6):
 m=32*2**i
 c=Q('.95')*m*m
 h=2*(12 if not i else 6)*10**9
 base+=h*lnup(3+(4*c+4*b*v/Q('2.718'))/(A-c))
 far+=h*lnup(3+(4*c+4*A)/(A-c))
print('both',int(base),'far',int(far))
assert far<10**12
assert (Q('.000165')-Q('3.1')/1080**2)**2/Q('.004')*1080**6>8*10**12
assert Q('.000004')*1200**6>8*10**12
l=2*(s1+s2)
assert Q('.0624')*4*900**3>l
cap=2*base+2*176*s2+l*900+10000
print('moment exponent',float(cap))

assert Q('.836')*k-Q(436**6,64000)+Q('.1')*436**4>10**8
assert (Q('.954')+Q(176,500))/8-Q('.0625')+Q('.0115')>Q('.1')
