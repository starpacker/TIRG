from pathlib import Path
from scipy.special import ndtri
from mpmath import iv
import csv
R=iv.mpf
iv.dps=32
root=Path(__file__).resolve().parents[1]
def phi(z):return iv.exp(-z*z/2)/iv.sqrt(2*iv.pi)
def mill(z,n):
 v=R(0)
 for i in range(n,0,-1):v=i/(z+v)
 return phi(z)/(z+v)
def up(z):return mill(z,32)
def low(z):return mill(z,33)
def tangent(t,z):
 s=iv.sqrt(2*t)
 m=(iv.exp(z*s)+iv.exp(-z*s))*iv.exp(-t)/2
 assert z>s
 call=up(z-s)+up(z+s)-2*m*low(z)
 assert call>0
 return m,call
def ceil(x):
 v=int(float(x.b)*1e32)
 v+=max(2,v//10**13)
 assert R(v)/10**32>x
 return v
E={int(k):R(int(m))/10**36 for k,m in csv.reader(open(root/'research338/excess.csv'))}
dx=R('.00064')
def build(mult):
 tail=R('1e-9')
 for t,b,p in [('3','4','1.82e-18'),('4','6','2e-21'),('6','38.4','9.36e-29')]:
  y=R(int(-ndtri(2*float(p))*100)-1)/100
  assert low(y)>2*R(p)
  tail+=(R(b)-R(t))*up(y-iv.sqrt(2*R(t)))
 slopes=[]
 for a,b in zip(list(E),list(E)[1:]):
  r=mult*(E[a]-E[b])/((b-a)*dx)
  assert 0<r<1
  z=R(round(-ndtri(float(r.mid)/2)*1e4))/10000
  m,c=tangent(b*dx,z)
  if slopes and m<slopes[-1][2]:m=slopes[-1][2]
  if slopes:assert m.a>=slopes[-1][2].a
  slopes.append((a,b,m,c))
 tail+=slopes[-1][2]*mult*E[4700]
 out={}
 for a,b,m,c in reversed(slopes):
  tail+=m*mult*(E[a]-E[b])+c*(b-a)*dx
  out[a]=ceil(tail)
 return out
if __name__=='__main__':
 assert max(E)==4700
 f=build(1);g=build(2)
 with open(Path(__file__).with_name('cost.csv'),'w') as file:
  for i in sorted(f):
   print(i,f[i],g[i],sep=',',file=file)
   if i%50==0 and i<=800:print(i,f[i]/1e32,g[i]/1e32)
