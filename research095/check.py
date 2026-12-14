from mpmath import iv
from itertools import product
iv.dps=40
R=iv.mpf
exp=iv.exp
sqrt=iv.sqrt
n=123;A=R('.146');B=R('.149');d=R('.00228');p=R('.246')
# residual versus scalable mean, derivative and Q terms
assert 3*d/(2*B)+6*15*d/(2*B*2*sqrt(3*p))+6*15*d**2/(2*B*3*p)<R('.6')
assert 30*(3*d*p+d**3)/24 < R('.6')*R('.0005')*R('12.99')*B*15
assert (30*(6*d/sqrt(3*p)+3*d**2/(sqrt(3)*p))+9*d+6*d**2/sqrt(3*p)+d**3/(sqrt(3)*p))/(6*B)<R('.6')
assert (B/2)**2<4*R('.05')*(R('.1')-B**2/2)
x=(3*82*sqrt(R('.002')))**(R(1)/3)
assert R('1.1')*d/B*82*x/(82*sqrt(R('.002'))+x**3/6)<R('.6')
# actual a_k/A, a_{k+1}/B
a=R(0);theta=[]
for k in range(64):
 b=a+R('.001')*(R('2.28')-R('2.68')*a)
 theta.append(R('.375')+R('.625')*b/A)
 a=b
assert a<A
z=sum(theta)/64
print('average',z,z**(R(31)/32))
assert z**(R(31)/32)<R('.684')
# deterministic tail
K=[1+9*sum(i*i for i in v) for v in product(range(-3,4),repeat=3) if sum(i*i for i in v)<=9]
s=15/sqrt(R('4.168'))
t=R('.004')
tail=2*2197*exp(-s*s/2)/(sqrt(2*iv.pi)*s)+exp(R('2.18')-R(525)/24)+exp(-t*125**2-sum(iv.log(1-2*t*q) for q in K)/2)+exp(-((sqrt(R(650))-R('12.4'))/R('1.87'))**2/2)
print('tail',tail)
assert tail<R('4e-9')
x=15;X=R(525)**R('.25');Q=125;F=650
u=R('.02')*F+A*(R('1.68')+X**2/2)+A*A*X/2+A**3/6
# zero shift gradient norm bound only if A_grad >=57
u=(sqrt((R('.02')*F)**2+R('2.28')**2))+A*(R('1.68')+X**2/2)+A**2*X/2+A**3/6
r=R('.001')*(Q+x*X**2/6+u)
R2=R('.001')*(82*(Q+x*X**2/6+u))
ri=sqrt(R(123))*r
Y=X+sqrt(ri*r)
yi=x+ri
Y2=sqrt(Y**4+6*Y**2*p+3*p**2)
Y3=sqrt(yi**2*Y**4+15*Y**4*p+45*Y**2*p**2+15*p**3)
P=B*(1+Y2/2+B*sqrt(Y**2+p)/2+B**2/6)
P0=A*(1+X**2/2+A*X/2+A**2/6)
non=R('.00025')*((Y3/3+P)*P+(x*X**2/3+P0)*P0)
ch=d*(1+(X+B)**2/2)+B*((x+B/2)*r+(ri*r+p)/2)
local=R('.0005')*(R2*P+Q*ch+R('12.99')*B*(Y+B/2)+sqrt(R('.002'))*(82*P+(Q+R2)*B*(sqrt(yi**2+p)+B/2)+R('28.59')*B*sqrt((Y+B/2)**2+3*p)))
v2=sqrt((ri*r)**2+6*r*r*p+3*p**2)
trap=(2*B*((ri+d)*(r+d)**2+3*p*(r+d))+2*x*(3*d*(r*r+p)+3*d*d*r+d**3)+3*d*(ri*r*r+3*r*p)+3*d*d*(r*r+p)+d**3*r+sqrt(R('.002'))*(6*B*(v2+2*d*sqrt(r*r+p)+d**2)+2*x*(6*d*sqrt(r*r+p)+3*d*d)+9*d*v2+6*d*d*sqrt(r*r+p)+d**3))/24
m=trap+local+non
bound=2*exp(R('.001')*u*u)*(z*m)**R('.8')
print('cap',m,u,bound)
assert bound<R('.684')
