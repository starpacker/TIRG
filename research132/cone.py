from pathlib import Path
from mpmath import iv
import csv
iv.dps=32
R=iv.mpf
here=Path(__file__).resolve().parent
n=393216
def upper(k,guess):
 if k>=n:return R(1)
 def test(p):
  a=iv.exp(iv.loggamma(n+1)-iv.loggamma(k+1)-iv.loggamma(n-k+1)+k*iv.log(p)+(n-k)*iv.log(1-p))
  rat=k*(1-p)/((n-k+1)*p)
  return rat<1 and a/(1-rat)<R('.007')/81
 u=int(float(guess)*10**8)+1
 inc=1
 while u<10**8 and not test(R(u)/10**8):
  u+=inc;inc*=2
 return R(min(u,10**8))/10**8
def phi(x):return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)
def up(x):return phi(x)/x
def low(x):return phi(x)*x/(1+x*x)
def cone():
 rows=list(csv.reader(open(here/'counts.csv')))
 assert [int(r[0]) for r in rows]==list(range(100,181))
 U=[(int(i),upper(int(k),v)) for i,k,v in rows]
 i0,j=max([(i,int(z)) for i,p in U for z in range(300,420) if low(R(z)/100)>p],key=lambda a:a[1]-a[0]*.015)
 print('cone',i0,j)
 levels=list(range(100,181))+list(range(182,231,2))+list(range(235,351,5))
 out=[(R(1),R(1))]
 for i,m in zip(levels,levels[1:]):
  p=U[min(i,180)-100][1]
  if i>=i0:
   # all strike arguments at least .004
   rad=10 if m<=200 else (9 if m<=246 else 7)
   z=R(j)/100+R(rad)*(i-i0)/700
   den=1-iv.exp(R(123-rad**2)/2+R(123)/2*iv.log(R(rad**2)/123))
   p=min(p,up(z)/den)
  out.append((R(m)/100,p))
 return out
if __name__=='__main__':
 data=cone()
 for x,p in data[::5]:print(float(x.mid),float(p.mid))


