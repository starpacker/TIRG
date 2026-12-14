from fractions import Fraction as R
from itertools import product
from collections import defaultdict
K={p:1+9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9}
tri=[(u,v,K[k]) for i,u in K.items() for j,v in K.items() if (k:=tuple(-a-b for a,b in zip(i,j))) in K]
def calc(a,t):
 b={}
 for u,v,w in set(tri):
  b[u,v,w]=2*(u-v)/(u+v+w+a)
 B=defaultdict(list)
 for u,v,w in tri:B[v].append((u,v,w))
 count={v:list(K.values()).count(v) for v in B}
 for _ in range(t):
  m={v:sum(b[i,j,k]/(k+1) for i,j,k in B[v])/count[v] for v in B}
  b={(i,j,k):(2*(i-j)-m[j]+m[i])/(i+j+k+a) for i,j,k in b}
 return b
def check(b):
 B=defaultdict(list)
 for u,v,w in tri:B[v].append((u,v,w))
 raw=cost=ext=0
 for v in B:
  cross=lo=hi=0
  n=list(K.values()).count(v)
  # q=82 can mix (3,0,0) vs (2,2,1)! split orbits
  pieces=defaultdict(list)
  for j in K:
   if K[j]!=v:continue
   for i,u in K.items():
    k=tuple(-p-q for p,q in zip(i,j))
    if k not in K:continue
    w=K[k]
    pieces[j].append((u,w))
  for j in pieces:
   cross=lo=hi=0
   for u,w in pieces[j]:
    x=b[u,v,w]; l=1/(w+R('1.685'))
    raw+=2*(u-v)*x*l/2
    cost+=x*x*(1+(u+v)*l+R('4.168')/w)/2
    assert 4*(u-v)*x>=(u+v)*x*x
    cross+=x/w
    lo+=min(x*l,x/w)
    hi+=max(x*l,x/w)
    ext+=(x+b[v,w,u]+b[w,u,v])**2/6
   cost+=(cross**2+max(lo**2,hi**2))/2
 if t==1:assert 2*raw-cost+ext>R('2620.18')
 print(float(raw),float(cost),float(ext),float(2*raw-cost+ext))
for t in range(3):
 b=calc(5,t)
 check({k:R(round(x*10**7),10**7) for k,x in b.items()})
