"""Four-step overrun and past likelihood. No paths or new sample points."""
from pathlib import Path
import sys
from math import prod
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'goal03r18'))
from clock import R,iv,F,rr,quantile,probability,mills
sqrt=iv.sqrt
h=R('.001')
c=24*R('1e-7')*81*337
Amax=R('.10')
p=64
up=(R(prod(123+2*j for j in range(2*p)))/2**(2*p))**(1/R(2*p))

def charge(prob,l,n):
 # Two coupled laws. Each has an independent bound from the common pre-hit point.
 first=up*(64*iv.exp(2*l))**(1/R(2*p))*prob**(-1/R(p))
 def step(j):return (first+R('62.5')/c)*(1+c)**j-R('62.5')/c
 # n transitions from earliest pre-hit to final observation, first observation n-4.
 return 2*R('1.23')/(48*sqrt(R(2)))*prob*sum((24*step(j))**R('.75') for j in (max(0,n-4),n))
def transfer(n,l):
 l=F(l)
 total=R(0)
 a=0
 for b in range(4,n+1,4):
  v=quantile(probability(l*64/b))-sqrt(2*rr(l))
  prob=mills(v,10)
  z=charge(prob,rr(l),n+4-a)
  print('startup horizon, hit by, p, charge',n,b,float(prob.b),float(z.b))
  total+=z
  a=b
 # Predictable suppression of any edge proposal above Amax
 edge=rr(l)+4*Amax
 prob=iv.exp(edge)*sqrt(4*rr(probability(F('6.4'))))
 cost=charge(prob,edge,4)
 print('edge p, charge',float(prob.b),float(cost.b))
 print('full W replacement',n,total+cost)
 return total+cost
def raw_score():
 from shift import Drive,D,hc
 iv.dps=44
 f=Drive(0)
 m=R(f.m)/(100*D)
 sigma=sqrt(R(sum(f.f.values()))/(10000*D**2))
 change=R('1.875')**R('.1')
 s=sqrt(h/2)*change*(m+hc(2,20)*sigma)*hc(1,20)
 w=R('2.46')*change*hc(1,60)**3/sqrt(R(10*19*46))
 cost=4*R('1.2')*s*w*rr(probability(F('6.4')))**R('.4')
 assert s<R('1.075') and w<3 and cost<R('3e-11')
 print('raw score restoration',s,w,cost)
def weights():
 # normalized action x=64T/q, q=j-1+lambda^2. Compute at q=4 then scale.
 mean=F('.001771')
 var=F('2.413e-7')
 grid=list(range(0,260,2))+list(range(260,400,5))+list(range(400,1000,20))+list(range(1000,3000,50))+list(range(3000,6401,100))
 e=R(0)
 for a,b in zip(grid,grid[1:]):
  x=F(a,1000)
  d=x/64-mean
  p=F(1) if d<=0 else var/(var+d*d)
  if x>=F('.26'):p=min(p,probability(x))
  u=R(b)/16000
  v=(iv.exp(2*u)-iv.exp(-2*u))/2
  z=(iv.exp(12*u)-4+3*iv.exp(-4*u))/8
  assert v>0 and z>0
  e+=2*(b-a)/16000*min(v,sqrt(v)*root(rr(p)*z,4))
 ue=sqrt(e)/4
 vo=sqrt(2*sqrt(rr(var+mean*mean))+4*ue**2)
 assert ue<R('.006718') and vo<R('.062099')
 print('conditional factors even per q, odd per sqrt(q)',ue,vo)
 # average q over j and lambda, and Jensen for square root
 for n,u,v in [(48,'.199','.443'),(60,'.258','.508')]:
  c=R(0)
  for j in range(4):
   q=j+R(1)/3
   c+=h*(sqrt(1+R(u)**2)*ue*q+R(v)*vo*sqrt(q))
  loss,budget,target=map(R,{48:('1.93e-11','.00019013','.00525'),60:('2.346e-8','.00021130','.00462')}[n])
  assert c<budget and loss+R('3e-11')+target*budget<R('1e-6')
  print('coefficient, allowed centered response L4',n,c,(R('1e-6')-loss-R('3e-11'))/c)
def root(a,n):return a**(1/R(n))
if __name__=='__main__':
 assert transfer(48,'3.6')<R('1.93e-11')
 assert transfer(60,'2.82')<R('2.346e-8')
 weights()
 raw_score()
