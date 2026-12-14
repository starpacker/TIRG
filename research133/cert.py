from pilot import K,orbits,test,t,sub,dot,Q,root
from pathlib import Path
from itertools import permutations,product
import numpy as np
Z=np.load(Path(__file__).with_name('skew.npz'))['Z'].tolist()
G={};start=0;var=Q(0);pairs=0
for d in sorted(orbits):
 pts=[x for x in K if sub(d,x) in K]
 n=len(pts)
 assert orbits[d]%n==0
 pairs+=orbits[d]
 B={x:{u:Z[start+i*n+j] for j,u in enumerate(pts)} for i,x in enumerate(pts)}
 start+=n*n
 G[d]=B
 for perm in permutations(range(3)):
  for sign in product([-1,1],repeat=3):
   def act(x):return tuple(sign[i]*x[perm[i]] for i in range(3))
   if act(d)!=d:continue
   P={x:act(x) for x in pts}
   assert all(B[x][u]==B[P[x]][P[u]] for x in pts for u in pts)
 def fields(x):
  y=sub(d,x);a=t(x);b=t(y);c=t(d)
  f=-dot(x,y)*int(c<=81)
  h=Q(2*(a*b-dot(x,y)**2),a+b+c)*int(0<c<=81)
  assert h*h<=a*b
  return f,f-h,(32*(a+1)-256)*b
 vec={x:fields(x) for x in pts}
 A=[]
 for x in pts:
  f,h,w=vec[x]
  var+=Q(orbits[d]//n*2,(1+t(x))*(1+t(sub(d,x))))*(3*f*f+h*h)/4
  row=[]
  for u in pts:
   assert B[x][u]==B[u][x]
   a,b,_=vec[u]
   entry=Q(441,1000)*w*int(x==u)-(3*f*a+h*b)/4-Q(B[x][u],4096)
   row.append((entry*(1<<40))//1-n*int(x==u))
  A.append(row)
 test(A)
assert start==len(Z) and pairs==122**2 and var<4392
for d,B in G.items():
 for x,row in B.items():
  for u,v in row.items():
   e=sub(x,sub(d,u))
   perm=sorted(range(3),key=lambda i:abs(e[i]))
   def act(a):return tuple(a[i] if e[i]>=0 else -a[i] for i in perm)
   assert v==-G[act(e)][act(x)][act(u)]
print('PSD',len(G),pairs,start,'variance',float(var))
