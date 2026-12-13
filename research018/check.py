from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
import json
root=Path(__file__).resolve().parents[1]
with ZipFile(next((root/'archive').glob('*Closeout*'))) as z:
 scales=json.loads(z.read('refresh_audit/direction_bridge/SPLIT_CONTROL.json'),parse_float=F)['scales']
p=list(map(F,['.24','.49','.27']))
h=[1,F('-.21'),-(p[0]-p[1]*F('.21'))/p[2]]
I=range(3)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
assert dot(p,h)==0
for noise in [F(1,10),F(1,1000)]:
 for eps in [F(0)]+scales:
  for n in [0,1,2,4,8]:
   total=[F(0)]*4
   for y in I:
    L=[1-2*noise if j==y else noise for j in I]
    a=[p[j]*L[j] for j in I]
    m=sum(a)
    K=[]
    for i in I:
     row=[p[j]*min(1,L[j]/L[i]) for j in I]
     row[i]+=1-sum(row)
     assert sum(row)==1 and min(row)>=0
     K.append(row)
    assert all(a[i]*K[i][j]==a[j]*K[j][i] for i in I for j in I)
    plus=sum(p[i]*(1+eps*h[i])*L[i] for i in I)
    minus=sum(p[i]*(1-eps*h[i])*L[i] for i in I)
    x=(plus-minus)/(plus+minus)
    t=[eps*b for b in h]
    for _ in range(n):t=[dot(row,t) for row in K]
    assert dot(a,t)==m*x
    for k in range(2,9,2):
     upper=dot(a,[v**k for v in t])
     def lower(g):return k*g**(k-1)*dot(a,t)-(k-1)*m*g**k
     lo=max(map(lower,t+[F(0)]))
     assert lo<=m*x**k<=upper
     total[k//2-1]+=upper-lo
   print(float(noise),float(eps),n,*['%.9e'%float(v) for v in total])
