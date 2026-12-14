from mpmath import iv
iv.dps=32
R=iv.mpf
s=iv.sqrt
N=2048
dt=R(64)/N
eps=R('.0005')
x=y=B=C=R(0)
A=lambda j:R('2.28')*(1-iv.exp(-R('.00268')*dt*j))/R('2.68')
for j in range(N):
 a=A(j+1)
 r=A(j)/R('.16')
 m=(1+eps)*(R('.00045609')-r*R('.00006839'))+(1+1/eps)*R('1e-7')*(a**3/R('.12'))**2
 v=(1+eps)*s((1-r)*R('2.698e-8')+r*R('1.891e-8'))
 w=s(m*m+v*v)
 x+=2*dt*m
 z=(s(y)+6*dt*w)**2
 if x*w<m*s(z):
  gain=m*x+v*s(z-x*x)
 else:gain=w*s(z)
 y+=12*dt*gain
 B+=dt*R('3.37')*a**4/16000
 C+=dt*R('.000005')*45*a*a
u=s(y/x)
D=x/2-x*x/y*iv.log((iv.exp(u)+iv.exp(-u))/2)+B+s(x)*C
print(x,y,B,C,D)
assert D<R('.00122853')
