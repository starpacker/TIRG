"""Independently verify exact certificate, no search/no physical steps."""
import json,itertools
from fractions import Fraction as F
from pathlib import Path
D=Path(__file__).resolve().parent;j=json.load(open(D/'WEIGHTED_BERNSTEIN_DR_CERTIFICATE.json'))
n=3;d=7;N=49
# complex integers represented tuple (real,imag); integrate products of actual 2*basis via exact convolution.
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a):return(a[0],-a[1])
def prod(p,q):
 o={}
 for k,a in p.items():
  for l,b in q.items():
   c=mul(a,b);v=o.get(k+l,(0,0));o[k+l]=(v[0]+c[0],v[1]+c[1])
 return o
def inn(p,q):return sum(mul(conj(a),q.get(k,(0,0)))[0]for k,a in p.items())
b=[{0:(2,0)}]
for k in range(1,4):b.extend([{k:(1,0),-k:(1,0)},{k:(0,-1),-k:(0,1)}])
db=[{k:mul((0,k),a)for k,a in v.items()}for v in b]
C=[prod(x,y) for x,y in itertools.product(b,b)];Dk=[prod(x,y)for x,y in itertools.product(b,db)]
G=j['gram'];scale=j['scale'];assert j['C1sq']=='185/4' and scale%64==0
scale0=scale//64;mon={}
for i,k in itertools.product(range(N),repeat=2):
 assert G[i][k]==G[k][i]
 a,b0=divmod(i,d);c,d0=divmod(k,d)
 key=tuple(sorted((a,c)))+tuple(sorted((b0,d0)))
 wanted=scale0*(185*inn(C[i],C[k])-4*inn(Dk[i],Dk[k]))
 mon[key]=mon.get(key,0)+G[i][k]-wanted
assert all(v==0 for v in mon.values())
A=[[F(z)for z in row]for row in G]
for i in range(N):
 pivot=A[i][i];assert pivot>0
 for j0 in range(i+1,N):
  for k in range(j0,N):A[k][j0]-=A[j0][i]*A[k][i]/pivot
print('Exact Fourier coefficient groups verified:',len(mon),'positive rational pivots:',N)
