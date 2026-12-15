"""All uniform-mode Hermite orders. Rational square completion."""
from fractions import Fraction as F
from math import factorial
r=F('2.670105867352688')
a,b,c,e=F('2.09'),F('2.514'),F('.722'),F('.08335')
def scalar(N):
 # U(x)+r²x²/4-r/2=A-B(x-d)²-e(x²-s)²
 s=F(8)
 B=c-r*r/4+2*e*s
 assert B>0
 d=b/(2*B)
 A=a-r/2+B*d*d+e*s*s
 assert A<r*N
 M=[[F(0) for i in range(N)] for j in range(N)]
 w=lambda j:F(factorial(j))/r**j
 for i in range(N):
  M[i][i]=w(i)*(r*i+100*(i<2)-(i==7 or i==8)-A)
 def add(v,weight):
  for j,x in v.items():
   for k,y in v.items():
    if min(j,k)>=0:M[j][k]+=weight*x*y
 for i in range(N-1):
  add({i-1:1,i:-d,i+1:(i+1)/r},B*w(i))
 for i in range(N-2):
  add({i-2:1,i:(2*i+1)/r-s,i+2:(i+1)*(i+2)/r**2},e*w(i))
 for i in range(N):
  if M[i][i]<=0:return False
  for j in range(i+1,min(N,i+5)):
   for k in range(i+1,min(N,i+5)):
    M[j][k]-=M[j][i]*M[i][k]/M[i][i]
 return True
if __name__=='__main__':
 print('A negative form established by retained squares for orders')
 for n in [12,16,20,24,32,40]:
  print(n,scalar(n))
 assert scalar(32)
