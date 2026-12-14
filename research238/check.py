from fractions import Fraction as Q
from math import factorial
def ex(x):return sum(Q(x)**i/factorial(i) for i in range(60))
k=132*10**9
n=42*10**9
A=1376**2
v=Q('.000224')
a=2*k
b=4*n
R=400
s1=35000000
s2=28000000
assert v*s1**2>a and v*s2**2>b
assert ex(1)>Q('2.718')
def lnup(x):
 for j in range(1,1100):
  if ex(Q(j,100))>x:return Q(j,100)
 raise ValueError
base=k*lnup(3+4*a*v/(Q('2.718')*R**2))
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
assert Q('.0624')*4*800**3>l
cap=2*base+2*176*s2+l*800+10000
print('moment exponent',float(cap))
