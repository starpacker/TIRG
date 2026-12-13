from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research067'))
from base import *
def upper(c):
 # bound max on [-24,24] by intervals width .5
 return max(c[0]+abs(c[1])*u+c[2]*(u if c[2]>=0 else u-F(1,2))**2+abs(c[3])*u**3+c[4]*(u-F(1,2))**4+F('1e-7') for u in (F(i,2) for i in range(1,49)))
for i in range(8):
 z=load(i)
 take=np.load(root/'research027'/('movie%d.npz'%i))['take']
 vals=[]
 for j in range(112):
  for name in ['S','T']:
   p=z[name][j]
   for k,u in enumerate([F('.3'),F('.02'),F('.002'),F('.0005')]):
    assert abs(sum(p[b,k-b] for b in range(k+1)))<u
   for a in (p,p.T):
    assert sum(abs(v)*l*24**(k+l-1) for (k,l),v in np.ndenumerate(a) if l and v)<4
  both=[]
  for rev in range(1+int(take[j])):
   b,c=coeff(z,j,rev)
   assert abs(b[1]-500)<3
   both.append(upper(c))
  vals.append(max(both))
 print(i,float(sum(vals)),float(max(vals)),flush=True)
