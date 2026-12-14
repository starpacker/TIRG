import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research132'))
from cone import *
rows={int(i):[R(int(w))/10**13 for w in (p,f,t)] for i,p,f,t in csv.reader(open(Path(__file__).resolve().parent/'clock.csv'))}
for i,j,v in [(321,178,'.004709'),(346,231,'.001443')]:
 p,f,u=rows[i]
 l=R(i)/1000
 sd=iv.sqrt(2*l)
 z=R(j)/100
 c=z*(iv.exp(z/2)+1)/(iv.exp(z/2)-1)
 def g(x):
  return (1-iv.exp(-x))*x-c*(1-iv.exp(-x/2))**2
 a=z+iv.log(2)-iv.exp(-2*z)
 assert a>2*l
 N=4096
 h=(9-a)/N
 tail=R(0)
 for k in range(N):
  x=a+h*k
  y=iv.log((iv.exp(x+h)+iv.exp(-x-h))/2)
  tail+=h*(phi((x-2*l)/sd)+phi((x+2*l)/sd))/sd*max(R(0),g(y))
 tail+=2*sd*phi((9-2*l)/sd)+4*l*up((9-2*l)/sd)
 ans=c*R(v)+u+iv.sqrt(p*f/2)+tail
 print(i,j,ans,tail)

