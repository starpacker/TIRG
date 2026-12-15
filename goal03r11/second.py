"""All uniform-mode Hermite orders. Rational square completion."""
from fractions import Fraction as F
from math import factorial
r=F('2.670105867352688')
a,b,c,h,e=map(F,['2.15','2.31','.716','.036','.052'])
# Lower bound on the nonzero-field mass from the score bound
from limit import cnt
v=sum(n/(F('4.65')+9*i) for i,n in cnt.items())-F('1.631')/(4*F('13.65')**2)
assert v>F('2.76694')
m2=F('7.3')-v
price=30*(1+r*F('1.2')**2)+5*(r*m2-1)**2/2
assert price<F('21.3')**2 and r*m2>2
def scalar(N):
 # U(x)+r²x²/4-r/2=A-B(x-d)²-e(x²-yx-s)²
 s=F(16)
 y=h/(2*e)
 B=c-r*r/4+2*e*s-e*y*y
 assert B>0
 d=(b+2*e*y*s)/(2*B)
 A=a-r/2+B*d*d+e*s*s
 assert A<r*N
 M=[[F(0) for i in range(N)] for j in range(N)]
 w=lambda j:F(factorial(j))/r**j
 for i in range(N):
  M[i][i]=w(i)*(r*i+30*(i<2)+5*(i==2)-(i==7 or i==8)-A)
 def add(v,weight):
  for j,x in v.items():
   for k,y in v.items():
    if min(j,k)>=0:M[j][k]+=weight*x*y
 for i in range(N-1):
  add({i-1:1,i:-d,i+1:(i+1)/r},B*w(i))
 for i in range(N-2):
  add({i-2:1,i-1:-y,i+1:-y*(i+1)/r,i:(2*i+1)/r-s,i+2:(i+1)*(i+2)/r**2},e*w(i))
 for i in range(N):
  if M[i][i]<=0:return False
  for j in range(i+1,min(N,i+5)):
   for k in range(i+1,min(N,i+5)):
    M[j][k]-=M[j][i]*M[i][k]/M[i][i]
 return True
if __name__=='__main__':
 print('conditional square price',float(price))
 print('A negative form established by retained squares for orders')
 for n in [12,16,20,24,32,40]:
  print(n,scalar(n))
 assert scalar(32)
