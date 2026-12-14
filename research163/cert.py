from pathlib import Path
from mpmath import iv
import csv
iv.dps=32
R=iv.mpf
h=Path(__file__).resolve().parent
data={int(i):[R(int(v))/10**13 for v in (p,f,u)] for i,p,f,u in csv.reader(open(h.parent/'research136/clock.csv'))}
def evalkl(j,x,y,delta,n=2048):
 a=R(x)/1000
 d=R(y)/10000
 s=a+d
 t=iv.exp(-s/2)
 w=1-iv.exp(-d)
 b1=s*(1-t*t)
 b2=1+(s-1)*t*t
 den=(d-w)*t*(1-t)-w*(1-t)**2
 A=(b1*t*(1-t)-(1-t)**2*b2)/den
 C=((d-w)*b2-w*b1)/den
 assert A>=1 and C>4
 assert a*(1+iv.exp(-a/2))<C*(1-iv.exp(-a/2)) and s*(1+t)>C*(1-t)
 l=R(j)/1000
 sd=iv.sqrt(2*l)
 def phi(q):return iv.exp(-q*q/2)/iv.sqrt(2*iv.pi)
 def start(u):
  e=iv.exp(u)
  return iv.log(e+iv.sqrt(e*e-1))
 lo=start(a);mid=start(s)
 assert lo>2*l
 def integral(lo,hi,n,left):
  dx=(hi-lo)/n
  tot=0
  for i in range(n):
   x=lo+dx*i
   u=x+dx
   z=iv.log((iv.exp(u)+iv.exp(-u))/2)
   f=A*(z-a-1+iv.exp(a-z)) if left else (1-iv.exp(-z))*z-C*(1-iv.exp(-z/2))**2
   tot+=f*dx*(phi((x-2*l)/sd)+phi((x+2*l)/sd))/sd
  return tot
 tail=integral(lo,mid,n//8,True)+integral(mid,9,n,False)
 tail+=2*sd*phi((9-2*l)/sd)*(1+2*l/(9-2*l))
 _,f,u=data[j]
 ans=C*R(delta)+tail+u+(A-1)*f
 print(j,x,y,*[float(z.mid) for z in (A,C,tail)],ans,flush=True)
 return ans
if __name__=='__main__':
 for row in [(295,1582,955,'.004709'),(300,1682,1120,'.00375'),(321,2072,1910,'.001443')]:
  evalkl(*row)
