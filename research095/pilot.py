from math import sqrt,exp
n=123;A=.146;B=.149;d=.00228;p=.246
x=15;X=500**.25;Q=120;F=410
u=.02*F+A*(1.68+X**2/2)+A*A*X/2+A**3/6
# zero shift gradient norm bound only if A_grad >=57
u=max(.02*F,sqrt((.02*F)**2+2.28**2))+A*(1.68+X**2/2)+A**2*X/2+A**3/6
r=.001*(Q+x*X**2/6+u)
R=.001*(82*(Q+x*X**2/6+u))
ri=sqrt(123)*r
Y=X+sqrt(ri*r)
yi=x+ri
Y2=sqrt(Y**4+6*Y**2*p+3*p**2)
Y3=sqrt(yi**2*Y**4+15*Y**4*p+45*Y**2*p**2+15*p**3)
P=B*(1+Y2/2+B*sqrt(Y**2+p)/2+B**2/6)
P0=A*(1+X**2/2+A*X/2+A**2/6)
non=.00025*((Y3/3+P)*P+(x*X**2/3+P0)*P0)
ch=d*(1+(X+B)**2/2)+B*((x+B/2)*r+(ri*r+p)/2)
local=.0005*(R*P+Q*ch+12.99*B*(Y+B/2)+sqrt(.002)*(82*P+(Q+R)*B*(sqrt(yi**2+p)+B/2)+28.59*B*sqrt((Y+B/2)**2+3*p)))
v2=sqrt((ri*r)**2+6*r*r*p+3*p**2)
trap=(2*B*((ri+d)*(r+d)**2+3*p*(r+d))+2*x*(3*d*(r*r+p)+3*d*d*r+d**3)+3*d*(ri*r*r+3*r*p)+3*d*d*(r*r+p)+d**3*r+sqrt(.002)*(6*B*(v2+2*d*sqrt(r*r+p)+d**2)+2*x*(6*d*sqrt(r*r+p)+3*d*d)+9*d*v2+6*d*d*sqrt(r*r+p)+d**3))/24
m=trap+local+non
print(u,r,R,ri,Y,yi,Y2,Y3,P,P0)
print(trap,local,non,m)
for k in [4,5,6,8]:print(k,2*exp(.00025*(k-1)*u*u)*m**(1-1/k))
