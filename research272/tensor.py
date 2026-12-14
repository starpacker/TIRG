from fractions import Fraction as Q
from pathlib import Path
exec(Path(__file__).with_name('pilot.py').read_text().split('def k(')[0])
from functools import lru_cache
L=math.lcm(*(q(p) for p in K))
a=125456;b=100000
@lru_cache(None)
def pair(x,y):
 z=tuple(i+j for i,j in zip(x,y))
 return w(x,y) if z in K or z==(0,0,0) else 0
def term(x,y,u,v):
 return b*pair(x,y)*pair(u,v)-(a*q(x)*q(u) if y==ng[x] else 0)
ng={x:neg(x) for x in K}
D={x:L//q(x) for x in K}
rows=defaultdict(int);tr=defaultdict(int);blocks=[]
for s,X in S.items():
 tot=0
 for x,y in X:
  val=0
  for u,v in S[neg(s)]:
   k=term(x,y,u,v)+term(x,u,y,v)+term(x,v,y,u)
   val+=k*k*D[u]*D[v]
   if y==ng[x]:tr[u]+=k*D[x]*D[u]
  val*=D[x]*D[y]
  tot+=val
  rows[x]+=val
 blocks.append(tot)
U=sum(blocks)
assert U==sum(rows.values())
for z in [Q(U*24,(3*b*L**2)**2),Q(72*sum(i*i for i in tr.values()),(3*b*L**2)**2),Q(sum(tr.values()),b*L**2),Q(max(rows.values()),U),Q(max(blocks),U)]:print(float(z))
assert U*24<975000*(3*b*L**2)**2
assert 72*sum(i*i for i in tr.values())<2500*(3*b*L**2)**2
assert abs(sum(tr.values()))<b*L**2
assert 50*max(rows.values())<U and 20*max(blocks)<U
assert 100*max(rows.values())<U and 1000*max(blocks)<29*U
