from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research311/transfer.py').read_text()
exec(src[:src.index('for M in')])
def F(x):return x*iv.log((1+x)/(1-x))
def D(x):return F(x)/x+2*x/(1-x*x)
b=R('.999')
for M in [24,28,32,36,40,44,48,52,56,60]:
 best=R(1)
 for i in range(30,min(140,5*M-1)):
  l=R(i)/10
  sd=iv.sqrt(2*l)
  z=(M-2*l)/sd
  a=cost[i]+sd*phi(z)/(1+z*z)
  if a<best:best=a;sel=i
 q=R('.25')
 C=(M+1+(1+q)*D(q))/(b-q)**2
 assert C>(F(b)-F(q)-D(q)*(b-q))/(b-q)**2
 print(M,sel,C.b,((1+iv.exp(-R(M)))*best).b)
