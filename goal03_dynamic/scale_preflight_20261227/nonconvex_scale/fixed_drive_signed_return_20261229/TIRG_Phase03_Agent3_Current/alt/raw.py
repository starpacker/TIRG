"""Direct small-spacing guarantee for the six-window arm. No dynamic fitting."""
from kinetic import *
from itertools import product
from functools import lru_cache
W={(0,1):1872,(0,2):-189,(0,3):16,(1,1):-720,(1,2):27,(2,1):144}
def terms():
 r=Counter()
 for (y,d),w in W.items():
  for u in product(range(2),repeat=4):
   rr=(u[0],*(y+1+d*j for j in u[1:]))
   for sg,t in [(1,rr),(-1,tuple(-i for i in rr))]:
    k=tuple(tuple(sorted(key for tx,key in zip(t,[c,a,b,b]) if tx==i)) for i in range(min(t),max(t)+1))
    r[k]+=w*(-1)**sum(u)*sg
 return {k:v for k,v in r.items() if v}
@lru_cache(None)
def pcap(legs,n):
 # Y multiple time marginals powers via ordinary Holder
 l=len(legs)
 return min(root(F(factorial(p*l))*prod(s[i] for i in legs)**p,2*p)*root(rho*F(p+1,p-1)**n) for p in range(2,23))
@lru_cache(None)
def stage(n,w):
 ret=defaultdict(F)
 ret[n,0]=max(abs(w-n*(F(167,2)+delta)),abs(w-n*(F(5,2)+delta)-9))
 if n>=2:ret[n-2,0]+=root(123*ff(n,2))*delta
 ret[n-1,1]+=V0*root(n*q[o])
 for d,V in [(2,t2),(3,t3)]:
  for r in range(min(n,d+1)):
   m=n+d-1-2*r
   if m>0:ret[m,3-d]+=V[r]*comb(d,r)*root(ff(n,r+1)*ff(m,d-r))
 return ret
@lru_cache(None)
def active(legs,omega,dep):
 y=source(legs,omega)
 v=defaultdict(F)
 if dep>1:
  for (n,j),z in active(legs,omega,dep-1).items():
   for (m,l),u in stage(n,omega).items():
    if j+l<=2 and m>0:v[m,j+l]+=z*u
  return {k:up(x)for k,x in v.items()}
 return {k:up(x) for k,x in y.items() if x and k[0]>0}
@lru_cache(None)
def expand(n,add,omega,dep):
 v={n:F(1)}
 for k in add:
  out=defaultdict(F)
  for j,x in v.items():
   out[j+1]+=root((j+1)*s[k])*x
   if j>=2:out[j-1]+=root(j*s[k])*x
  v=out
 y={(i,0):p for i,p in v.items()}
 for d in range(dep):
  out=defaultdict(F)
  for (j,g),x in y.items():
   for (m,l),u in stage(j,omega).items():
    if g+l<=2 and m>0:out[m,g+l]+=x*u
  y=out
 return {k:up(x) for k,x in y.items()}
def price(k,w,d=7):
 left=tuple(i for z in k[:-1]for i in z)
 if not left:return [F(0)]*3
 tail=[F(0)]*3
 u=F(w,len(k)-1)
 v={}
 legs=()
 for i in range(len(k)-1,0,-1):
  legs=k[i]+legs
  left=tuple(j for z in k[:i] for j in z)
  y=defaultdict(F)
  for j in range(1,d+1):
   for (n,l),z in active(legs,u,j).items():
    y[j,n,l]+=z/factorial(j)
  for (pj,n,l),z in v.items():
   for j in range(d+1-pj):
    for (m,r),x in expand(n,k[i],u,j).items():
     if l+r<=2:y[pj+j,m,l+r]+=z*x/factorial(j)
  v={}
  for (j,n,l),x in y.items():
   if j<d:v[j,n,l]=up(x)
   elif j==d:tail[l]+=x*pcap(left,n)
 return tail

if __name__=="__main__":
 w=400
 total=[F(0)]*3
 ts=terms()
 print("distinct stationary ordered contributions",len(ts))
 for k,m in ts.items():
  for j,x in enumerate(price(k,w)):total[j]+=x*abs(m)/432
 print("raw bounds",*map(float,total))
 def guard(h):
  cost=sum(x*y for x,y in zip(total,timeprice(4*h)))
  return h**3 * expup(w*h) * cost
 left=0;right=10000
 while left+1<right:
  mid=(left+right)//2
  if guard(F(mid,10**9))<F(2867,10): left=mid
  else:right=mid
 print("h*1e9",left,"shifted loss",float(guard(F(left,10**9))))
 assert guard(F(1450,1000000000))<F(2867,10)
