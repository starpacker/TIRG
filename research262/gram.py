from pathlib import Path
import sys,functools,itertools,math
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research259'))
from lead import K,m,w
from collections import defaultdict,Counter
P=list(K)
H={k:i for i,k in enumerate(P)}
q=np.array([1+m+t for t in K.values()])
opp=lambda i:122-i
g=.02
def sub(i,j):
 return H.get(tuple(x-y for x,y in zip(P[i],P[j])))
@functools.lru_cache(None)
def pair(i):
 return [(j,sub(i,j)) for j in range(123) if sub(i,j)!=None]
@functools.lru_cache(None)
def cube(i):
 # intermediate sums outside the ball must also be included
 c=Counter()
 for a in range(123):
  for b in range(a,123):
   j=H.get(tuple(x-y-z for x,y,z in zip(P[i],P[a],P[b])))
   if j is not None and j>=b:
    c[a,b,j]=1 if a==j else (3 if a==b or b==j else 6)
 return list(c.items())
def vec(d):
 out=defaultdict(float)
 def put(p,x):
  out[p]+=x
  for a,i in enumerate(p):
   for b in range(a+1,len(p)):
    if p[b]==opp(i):
     r=p[:a]+p[a+1:b]+p[b+1:]
     # recursion with ordered left indices
     put2(r,x/q[i],a)
 def put2(p,x,start):
  out[p]+=x
  for a in range(start,len(p)):
   for b in range(a+1,len(p)):
    if p[b]==opp(p[a]):
     put2(p[:a]+p[a+1:b]+p[b+1:],x/q[p[a]],a)
 for p,x in d.items():put(p,x)
 return out
def build(k):
 l=opp(k)
 out=defaultdict(lambda:defaultdict(float))
 h0=round(2*q[k],10)
 def act(p,h,f,drive):
  d=out[h,drive]
  for r,i in enumerate(p):
   rest=p[:r]+p[r+1:]
   if drive:
    for a,b in pair(i):
     d[tuple(sorted(rest+(a,b)))]+=f*g*w(P[a],P[b])
   else:
    d[tuple(sorted(p))]+=f*m
    for u,n in cube(i):
     d[tuple(sorted(rest+u))]-=f*n/6
 act((k,l),h0,1,False)
 for i,j in pair(k):
  z=2*g*w(P[i],P[j])
  if not z:continue
  h=round(q[i]+q[j]+q[l],10)
  for drive in [False,True]:
   for a,f in [(h0,z/(h-h0)),(h,-z/(h-h0))]:
    act((i,j,l),a,f,drive)
 return out
def gram(out):
 hs=sorted(set(h for h,d in out))
 idx={h:i for i,h in enumerate(hs)}
 mat=defaultdict(lambda:np.zeros(len(hs)))
 for (h,d),p in out.items():
  for u,x in vec(p).items():
   mat[d,u][idx[h]]+=x
 G=defaultdict(lambda:np.zeros((len(hs),len(hs))))
 for (d,u),x in mat.items():
  if len(u)==0:continue
  a=math.prod(math.factorial(n) for n in Counter(u).values())/math.prod(q[i] for i in u)
  G[d,len(u)]+=a*np.outer(x,x)
 return np.array(hs),G,mat[True,()]
if __name__=='__main__':
 hs,G,avg=gram(build(H[1,0,0]))
 x,wg=np.polynomial.legendre.leggauss(64)
 c=np.exp(m*m)
 for a,b in [(0,.048),(.048,.064)]:
  t=(x+1)*(b-a)/2+a
  W=np.exp(np.outer(t-.064,hs))
  if a==0:W-=np.exp(np.outer(t-.048,hs))
  def avgw(y):return wg@y*(b-a)/2
  print(a,b,'source',avgw(W@avg))
  for (drive,n),v in sorted(G.items()):
   y=np.sqrt(np.maximum(0,((W@v)*W).sum(1)))
   scale=(.471 if n%2==0 else .837)*math.sqrt(c)+(math.sqrt(c-1) if drive else 0)
   print(drive,n,avgw(y),avgw(y)*scale)
