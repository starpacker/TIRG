"""Exact path enumeration with reversible edges and negative spectrum."""
from fractions import Fraction as F
from itertools import product
# symmetric transition matrix, eigenvalues 1,-4/5,7/10
P=[[F(i,20) for i in row] for row in [[1,17,2],[17,1,2],[2,2,16]]]
def dot(a,b):return sum(i*j for i,j in zip(a,b))/F(3)
def action(v):return [sum(x*y for x,y in zip(row,v)) for row in P]
def add(v,w):return [x+y for x,y in zip(v,w)]
def H(n,v):
 z=[0]*3
 for i in range(n):z=add(v,action(z))
 return z
def verify(P,raw,r,k):
 s=[[F(v)-sum(x*y for x,y in zip(row,q)) for v in row] for row,q in zip(raw,P)]
 b=[sum(P[j][i]*s[j][i] for j in range(3)) for i in range(3)]
 h=H(r,b)
 e=w=t=proj=norm=first=avg=0
 for path in product(range(3),repeat=2*r+k+1):
  prob=F(1,3);S=T=C=U=0
  for i,(x,y) in enumerate(zip(path,path[1:])):
   prob*=P[x][y]
   if i<r+k:S+=s[x][y]
   if i>=r:T+=s[y][x]
   if r<=i<r+k:C+=s[x][y];U+=s[y][x]
  M=U+h[path[r+k]]
  e+=prob*S*T;w+=prob*C*C;t+=prob*M*M
  proj+=prob*S*M;norm+=prob*(M+C)**2
  first+=prob*(C-U+h[path[r]]-h[path[r+k]])**2
  avg+=prob*(S-C)*T
 assert e==proj and t==w+dot(h,h) and avg==dot(h,H(r+k,b))
 assert 2*(e+w)-norm==2*avg-dot(h,h)>=dot(h,h)
 assert first<=4*w
 print('burn,window,ST,slack,projected first,ceiling',r,k,e,2*(e+w)-norm,first,4*w)
for raw in [[[0,1,-1],[-1,0,1],[1,-1,0]],[[1,3,-2],[1,3,-2],[1,3,-2]],[[1,0,0],[0,1,0],[0,0,1]]]:
 for r,k in [(0,2),(2,2),(2,1)]:
  verify(P,raw,r,k)
# polynomial identity for frozen overlapping intervals
n=[sum(1 for i in range(64) if 48<=i+d<112) for d in range(1,112)]
def mult(v,w):
 a=[0]*(len(v)+len(w)-1)
 for i,x in enumerate(v):
  for j,y in enumerate(w):a[i+j]+=x*y
 return a
left=mult(n,[1,-2,1])
assert {i:x for i,x in enumerate(left) if x}=={0:17,1:-16,48:-2,112:1}
