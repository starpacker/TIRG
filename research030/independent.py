from pathlib import Path
# Reuse second (integer, upper-rounded) covariance computation from 023.
source=(Path(__file__).resolve().parents[1]/'research023/independent.py').read_text()
exec(source.split('M=sum(ceil')[0])
assert low>=333*grid//100 and high<=337*grid//100
assert sum(F(q-1,q+F('3.37')/2) for q in K.values())>114
assert sum(F((q-1)*d[i],q*grid) for i,q in K.items())<F('114.24')
for r in (0,4):
 T={i:sum(ceil((9*sum(x*y for x,y in zip(i,j))-r)**2*d[j],K[i]*K[j]) for j in K if sub(i,j) in K) for i in K}
 H=sum((ceil(2*abs(q-1-r)*grid,q)+8*T[i])**2 for i,q in K.items())
 mu=(F(1,4)+2*F(sum(T.values()),grid))/10**7
 B={(i,j):9*sum(x*y for x,y in zip(i,j))+r if plus(i,j) in K else 0 for i,j in product(K,repeat=2)}
 tensor=0
 for i,j in product(K,repeat=2):
  neg=tuple(-x-y for x,y in zip(i,j))
  for l in K:
   k=sub(neg,l)
   if k not in K:continue
   num=8*(B[i,j]*B[k,l]+B[i,k]*B[j,l]+B[i,l]*B[j,k])
   tensor+=ceil(grid*num*num,K[i]*K[j]*K[k]*K[l])
 var=F(6*H+tensor*grid,12*grid**2*10**14)
 print('trace',r,float(mu),float(var),tensor/grid)
 assert mu<F('.000466') and var<F('3.8e-8')
iv.dps=100
Q=iv.mpf
m=Q('.000466');v=Q('3.8e-8')
# Positive root for the fourth moment coefficient.
k=12*m*m+18*v+6*iv.sqrt(8*v*m*m+9*v*v)
assert k<Q('4.977e-6')
x=128*m;y=k*4096
z=iv.sqrt(y/x)
H=x/2-x*x/y*iv.log((iv.exp(z)+iv.exp(-z))/2)
# Integrate the deterministic shift envelope by monotone rectangles.
a0=Q('2.28');A=Q(0);B=Q(0)
for j in range(1,1025):
 a=a0*(1-iv.exp(-Q('2.68')*j/16000))/Q('2.68')
 A+=a*a/16
 B+=a**4/16
w=Q('3.37')
delta=H+B*w/16000+2*A*iv.sqrt(x*iv.sqrt((w*w+2*w)*(m*m+v))/16000)
print('reverse KL',delta)
t=Q('.001642')
assert delta<t
for n in [214,216]:
 term=iv.atan2(8,1);s=term
 for j in range(1,n+1):
  term=Q(8)**(2*j-1)/(2*j-1)-term
  s+=comb(n,j)*(1-iv.exp(t))**j*term
 ans=s*iv.exp(-n*t)/iv.pi
 print('Fourier',n,ans)
 if n==214:assert ans>Q('.2007')
