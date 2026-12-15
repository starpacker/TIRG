"""Joint physical time and action clock pricing. No paths."""
from law import here,root,N,p
from normal import cdf,step,iv,R,F,rr,pair,seed,grid_up
from pathlib import Path
from functools import lru_cache
import csv,sys
sys.path.insert(0,str(root/'goal03r18'))
import clock as c18
iv.dps=45
a=F('.160')
b=F('.31')
B=F('.235')
mu=F('.11046')
alpha=a/b
breaks=[F(i,100) for i in (8,17,26,36,47,60,76,100)]
def law():
 with (here/'counts.csv').open() as f:
  counts=[(int(k),int(v)) for k,v in csv.reader(f)]
 assert [k for k,v in counts]==list(range(1600,3401))
 assert all(x>=y for (_,x),(_,y) in zip(counts,counts[1:]))
 levels=dict(c18.excess)
 s=min(v for x,v in levels.items() if x<=F('.34'))
 for k,u in reversed(counts[:-1]):
  s+=p(u)/10000
  x=F(k,10000)
  if k%5==0:levels[x]=min(levels.get(x,1),s)
 # lower convex hull of upper values, not of differences
 hull=[]
 for x,y in sorted(levels.items()):
  while len(hull)>1:
   (u,q),(v,r)=hull[-2:]
   if (r-q)*(x-v)<(y-r)*(v-u):break
   hull.pop()
  hull.append((x,y))
 out=[]
 for (x,y),(u,q) in zip(hull,hull[1:]):
  slope=(y-q)/(u-x)
  assert 0<slope<1
  pts=[x]+[v for v in sorted({a,b,B}) if x<v<u]+[u]
  for lo,hi in zip(pts,pts[1:]):
   out.append((lo,hi,y-slope*(lo-x),y-slope*(hi-x),seed(slope)))
 assert all(v[-1]<=w[-1] for v,w in zip(out,out[1:]))
 assert all(R(v[-1])/step>=iv.sqrt(2*rr(B)) for v in out if v[0]>=b)
 return out
grid=law()
def far():
 # R(X>3.008)<=c18 probability. Hölder with X in L8.
 from math import prod
 X8=F(64,10**7)*F('12.2')*prod(123+2*j for j in range(16))
 p0=c18.probability(F('3.008'))
 v=rr(X8)**(R(1)/8)*R('12.2')**(R(7)/8)*R('.0000064')**(R(7)/8)
 t=rr(B)
 v4=(iv.exp(12*t)-4+3*iv.exp(-4*t))/8
 return 2*v*iv.sqrt(v4)*rr(p0)**(R(3)/8)
@lru_cache(None)
def fee(t):
 # integral from a and from b to infinity
 total=res=R(0)
 for x,y,s,r,z in grid:
  cost,m=pair(rr(t),z)
  v=cost*rr(y-x)+m*rr(s-r)
  total+=v
  if x>=b:res+=v
 end=m*rr(r)+far()
 return total+end,res+end
def layer(c,stop,begin=B):
 # 2*E V^2, normalized clock x; extends last price, no subtraction.
 total=R(0)
 for x,y,s,r,z in grid:
  if y<=begin:continue
  if c*x>=stop:break
  h=rr(c*y)
  assert R(z)/step>iv.sqrt(2*h)
  cost,m=pair(h,z)
  total+=rr(c)*(cost*rr(y-x)+m*rr(s-r))
 return total+rr(c*r)*m
def build():
 tail=fee(B)[1]
 hprev=F()
 terms=[]
 for i,t in enumerate(breaks):
  A,L=fee(B*t)
  s=A-rr(alpha)*L+rr(alpha)*tail
  extra=R(0) if t==1 else rr(1-alpha)*layer(t,B*breaks[i+1])
  early=R(0) if t==1 else rr(1-alpha)*layer(F('.80')*t,B*breaks[i+1],F('1.25')*B)
  terms.append((hprev,t,s,extra,early))
  hprev=t
  print('group',float(t),float(s.b),float(extra.b),flush=True)
 return terms
def gronwall(terms,c):
 t=rr(c)
 k=2*rr(a)*t
 l=2*rr(mu)*t
 value=2*rr(a)/t*((iv.exp(k)-1)/k-(iv.exp(k)-iv.exp(-l))/(k+l))
 for x,y,s,extra,early in terms:
  value+=s*(iv.exp(k*(1-rr(x)))-iv.exp(k*(1-rr(y))))/k
  split=iv.exp(k*(1-R('.80')*rr(y)))
  value+=extra*split+early*(iv.exp(k)-split)
 return value
if __name__=='__main__':
 print('grid size',len(grid),'far',far(),flush=True)
 terms=build()
 first=gronwall(terms,F(1))
 print('early',first,flush=True)
 for stop in ['1.92','2.08','2.16','2.24','2.32','2.40','2.56','3.008']:
  cost=layer(F(1),F(stop))
  y=first+cost
  print(stop,float(cost.b),float(iv.sqrt(y).b),float(iv.sqrt(y+1-iv.exp(-2*rr(mu))).b),flush=True)
