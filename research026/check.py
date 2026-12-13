from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'out'))
from finite import Q,check,clock,ep
from math import factorial
em=Q('2.71828');eu=Q('2.71829')
assert em<ep(1) and ep(1)+Q(2,factorial(40))<eu
_,high=check(64,650,150,44)
assert clock(64,44)[1]==65
assert ep(Q('2.36'))>Q(1300,123)
assert clock(64,150)[0]<650-Q(123,2)*Q('3.36')
N=112
assert 12**4>650*24 and 125**2>=650*24 and 12**2>=123
assert 12+Q(82*12+144*125//6+Q(12*1300,50),1000)+2<20
tail=(64+113)*em**(-150)+112*2**62*em**(-500)
assert tail<Q('2e-63')
R=21;h=Q(1,1000)
G=82*R+144*R**3//6
P=1+6*R**2
D=2*R+h*(G+Q(12*81*R**2,50))
E=2+h*P
q1=D*E/(2*h)
q2=(E**2+D*h*R)/(2*h)
M=10**8
assert 2*G+2*q1<M and 2*P+2*q2<M
assert 2*42/41<M and 6*(42/41)**2+4/41<M
J=3*N+2
V=(N+1)*(4*J**2+2*N*(2*J+2))*M**2
print('log derivative, second, curvature',float(2*G+2*q1),float(2*P+2*q2),V)
for k in (20,25,30,35,36):
 step=Q(1,10**k)
 err=2*(step**2*V/16+2*tail)
 upper=(65+eu**65-1)*err/2+high
 print('period, L1 sum, symKL',k,float(err),float(upper))
assert upper<Q('2e-16')
