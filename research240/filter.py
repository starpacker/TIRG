from fractions import Fraction as Q
from math import factorial
def cosh(x):return sum(x**(2*i)/factorial(2*i) for i in range(10))+2*x**20/factorial(20)
def ex(x):return sum(Q(x)**i/factorial(i) for i in range(40))
def lnup(x):
 for j in range(1,1000):
  if ex(Q(j,100))>x:return Q(j,100)
 raise ValueError
A=840**2
k=14200000000
R=280
v=Q('.000224')
a=2*k
n=10575000000
b=4*n+2
assert 2*Q(305,280)**2-1>cosh(Q('.838'))
assert Q('.838')*k-Q(305**6,64000)+Q('.1')*305**4>10**8
assert Q('.44')*350**4-Q(350**6,64000)+Q('1.387')*k<-10**8
assert Q('.01')**2*(350**2-R**2)>4
assert 6*Q(350**5,64000)-Q('1.76')*350**3>Q('.01')*k
assert sum(Q('1.387')**(2*i)/factorial(2*i) for i in range(9))>Q('2.125')
assert ex(1)>Q('2.718')
base=k*lnup(3+4*a*v/(3*Q('2.718')*R**2))
far=k*lnup(3+4*Q(700,R)**2)
slope=tot=0
for j in range(8):
 m=4*2**j
 c=Q('.99')*m*m
 r=Q('.00235')*m
 assert 1+2*c/(A-c)>cosh(r)
 h=2*(2350000000 if j==0 else 1175000000)
 slope+=h*r
 tot+=h
 assert slope>Q(2*m,8)*350**3+10**6
 base+=h*lnup(3+(4*c+4*b*v/Q('2.718'))/(A-c))
 far+=h*lnup(3+(4*c+4*A)/(A-c))
assert tot==2*n and slope>Q('.34')*350**4+100
print('base far',base,far)
assert far<2*10**11
assert (Q('.000165')-Q('3.1')/630**2)**2/Q('.004')*630**6>3*10**11
assert Q('.0000032')*700**6>3*10**11
s1=20000000
s2=14000000
assert v*s1**2>3*a and v*s2**2>b
l=2*(s1+s2)
assert Q('.0624')*4*660**3>l+1
cap=2*base+2*140*s2+l*660+10000
print('moment exponent',cap)

