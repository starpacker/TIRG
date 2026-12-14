from fractions import Fraction as Q
from math import factorial
def cosh(x):return sum(x**(2*i)/factorial(2*i) for i in range(10))+2*x**20/factorial(20)
def exp(x):return sum(Q(x)**i/factorial(i) for i in range(80))
L=26*10**6
A=1376**2
k=132*10**9
n=0
slope=0
for j in range(6):
 m=32*2**j
 c=Q('.95')*m*m
 r=Q('.0014')*m
 assert 1-Q(A,4*L)>Q('.95')
 assert 1+2*c/(A-c)>cosh(r)
 assert 3+(4*c+16*L)/(A-c)<exp(7)
 nj=(12 if j==0 else 6)*10**9
 slope+=2*nj*r
 n+=nj
 assert slope>Q(2*m,8)*500**3+10**7
 print(m,n,float(slope),float(slope-Q(2*m,8)*500**3))
assert slope>Q('.44')*500**4+100
assert Q('.000224')*2*n/L<Q('.75')
LF=40*10**6
assert Q('.000224')*k/LF<Q('.75')
assert 2*Q(436,400)**2*(1-Q(436**2,4*LF))-1>cosh(Q('.836'))
assert Q('.836')*k>Q(436**6,64000)+100
assert Q(32*LF,400**2)<exp(9)
cap=9*k+14*n
print(cap,2*cap+100)
