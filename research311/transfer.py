from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research309/replay.py').read_text().split('exec(src[src.index(\'L=R')[0]
exec(s)
def phi(z):return iv.exp(-z*z/2)/iv.sqrt(2*iv.pi)
def rate(r,t):
 a=1;b=20000
 while b>a+1:
  m=(a+b)//2; z=R(m)/1000
  if phi(z)*z/(1+z*z)>r:a=m
  else:b=m
 z=R(a)/1000
 assert phi(z)*z/(1+z*z)>r
 y=z-iv.sqrt(2*t)
 assert y>0
 return phi(y)/y
loss=R('1e-18')+R('48.8')*rate(2*table[140],R(14))
cost={}
for i in range(139,29,-1):
 loss+=rate(2*table[i],R(i+1)/10)/5
 cost[i]=loss
for M in (16,18,20,22,24,26,28,30,32):
 best=R(1)
 for i in range(30,min(140,5*M-1)):
  l=R(i)/10
  sd=iv.sqrt(2*l)
  z=(M-2*l)/sd
  a=cost[i]+sd*phi(z)/(1+z*z)
  if a<best:best=a;sel=i
 err=(iv.exp(R(M))+2*M)*R('5.363e-24')
 print(M,sel,best.b,err.b,((1+iv.exp(-R(M)))*best+err).b)
