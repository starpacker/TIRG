from mpmath import iv
iv.dps=40
R=iv.mpf
exp=iv.exp
sq=iv.sqrt
# fixed box
T=R('.3')
u=sq(R(74))
assert u*(exp(2*T*u)+1)/(exp(2*T*u)-1)<9
ew=1+exp(R(9))/148
m4=R(101)/R('.09')
A=R('.35')*sq(ew*8*(m4+748))
print(ew,m4,A)
assert A<400
# stride k*.004; lags from 5 and up
for stride in [5,50,250,1000,2000,3000,4000]:
 c=R('.004')*stride
 k=1
 while (k*c-R('.316'))<=0 or 200*16>exp(R('1.4')*(k*c-R('.316')))-1:k+=1
 t=k*c-R('.316')
 rem=2*(R(200)/(exp(R('1.4')*t)-1))**R('.25')/(1-exp(-R('.35')*c))
 C=1+2*(k-1+rem)
 print(stride,k,C,C*c)
