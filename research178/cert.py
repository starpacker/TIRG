from pathlib import Path
from mpmath import iv
import csv
iv.dps=32
R=iv.mpf
root=Path(__file__).resolve().parents[1]
table={int(i):[R(int(x))/10**13 for x in row] for i,*row in csv.reader(open(root/'research136/clock.csv'))}
def phi(x):return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)
def low(x):return phi(x)*x/(1+x*x)
def passive(i):
 p=table[i][0]
 lo,hi=1000,20000
 while hi-lo>1:
  j=(lo+hi)//2
  if low(R(j)/1000)>p:lo=j
  else:hi=j
 v=R(lo)/1000
 assert low(v)>p
 z=v+iv.sqrt(2*R(i)/1000)
 return 2*phi(z)/z
r={i:passive(i) for i in range(290,510)}
def bound(delta,S,C,B,h,J,n=4096):
 s=R(S);C=R(C);h=R(h);l=R(J)/1000
 t=iv.exp(-s/2)
 a=s+iv.log((1-s)*t*t+C*t*(1-t))
 assert C>4 and s>a and a>0 and a<C*(1-t)-1+t*t
 k=a-R(B)/1000
 assert k>l
 sd=iv.sqrt(2*l)
 v=iv.exp(k+l)
 left=iv.log(v+iv.sqrt(v*v-1))
 dx=(9-left)/n
 front=table[J][1]
 for j in range(n):
  x=left+dx*j
  u=x+dx
  y=iv.log((iv.exp(u)+iv.exp(-u))/2)-l-k
  front+=dx*(y-1+iv.exp(-y))*(phi((x-2*l)/sd)+phi((x+2*l)/sd))/sd
 front+=2*sd*phi((9-2*l)/sd)*(1+2*l/(9-2*l))
 back=table[510][2]-table[510][1]+R('1.001e-9')
 for j in range(B,510):
  u=R(j+1-B)/1000
  back+=iv.exp(k)*(iv.exp(u/h)-iv.exp(-u))*r[j]/1000
 ans=C*R(delta)+(1+h)*front+back
 print(delta,a,front,back,ans,flush=True)
 return ans
if __name__=='__main__':
 bound('.00122853','2.3345','4.40272',308,'.096',305)
 bound('.00327','1.9845','4.2986',290,'.088',290)

