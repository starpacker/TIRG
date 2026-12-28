"""Exact rational interval Wick algebra, pure J, matched xi/L=.280. No physical sampling."""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from itertools import product
import argparse,json

class I:
 def __init__(self,l=0,u=None):self.l=F(l);self.u=self.l if u is None else F(u);assert self.l<=self.u
 def __add__(self,o):
  o=o if isinstance(o,I) else I(o);return I(self.l+o.l,self.u+o.u)
 __radd__=__add__
 def __neg__(self):return I(-self.u,-self.l)
 def __sub__(self,o):return self+-o
 def __rsub__(self,o):return I(o)+-self
 def __mul__(self,o):
  o=o if isinstance(o,I) else I(o);v=[self.l*o.l,self.l*o.u,self.u*o.l,self.u*o.u];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=o if isinstance(o,I) else I(o);assert o.l*o.u>0;return self*I(1/o.u,1/o.l)
 def __rtruediv__(self,o):return I(o)/self
 def __bool__(self):return self.l!=0 or self.u!=0
 def out(self,den=10**15):
  lo=self.l*den;hi=self.u*den;return [str(F(lo.numerator//lo.denominator,den)),str(F(-((-hi.numerator)//hi.denominator),den))]

# Original comparison OU q and fixed circular detector noise (rotated B triangle).
h=F(1,250); qs=[F('11.974'),F('20.974'),F('47.974')]; ns=[F('0.0007476619160650642'),F('0.00043839161449976796'),F('0.0002236587457687685')]
@lru_cache(None)
def ex(x):
 t=F(1);y=t;prev=y
 for j in range(1,61):t*=(-x)/j;prev=y;y+=t
 assert x<60
 return I(prev,y)
u=[12,21,48]; w=[F('-.115'),F('-.195'),F('-.92')]
weights=[h*w[i]*(81-2*u[i])/(ex(h*u[i])-ex(h*(81-u[i]))) for i in range(3)]
# mode 0 omitted e, mode1 b, mode2 c. Triangle (e,b,-c).
@lru_cache(None)
def C(mode,t,s):return ex(qs[mode]*h*abs(t-s))/qs[mode]+(ns[mode] if t==s else 0)
@lru_cache(None)
def moment(word):
 if not word:return I(1)
 m,t,s=word[0]; rest=word[1:]; ans=I(0)
 for j,(m2,t2,s2) in enumerate(rest):
  if m==m2 and s==-s2:ans+=C(m,t,t2)*moment(rest[:j]+rest[j+1:])
 return ans
wr=lambda x:tuple(sorted(x));conj=lambda word:tuple((m,t,-s)for m,t,s in word)
tri=lambda ts:tuple((i,ts[i],1 if i<2 else -1) for i in range(3))
A=[(tri([2,2,2]),I(-F(1,2))),(conj(tri([2,2,2])),I(-F(1,2)))]
O=[]
for edge in range(4):
 for i in range(3):
  for sign in [1,-1]:
   times=[edge]*3 if sign==1 else [edge+1]*3;times[i]=edge+1 if sign==1 else edge
   word=tri(times); coeff=weights[i]*F(sign,8)
   O.extend([(word,coeff),(conj(word),coeff)])
def power(m,t):return ((m,t,1),(m,t,-1))
def Wedge(i,j):return [(power(1,i)+power(2,j),I(1)),(power(2,i)+power(1,j),I(-1))]
def prodmean(terms):
 ans=I(0)
 for a,ca in terms[0]:
  for b,cb in terms[1]:
   for c,cc in terms[2]:ans+=ca*cb*cc*moment(wr(a+b+c))
 return ans
def Wcenter(i,j):
 mb=1/qs[1]+ns[1];mc=1/qs[2]+ns[2]
 return Wedge(i,j)+[(power(1,i),I(-mc)),(power(1,j),I(mc)),(power(2,i),I(mb)),(power(2,j),I(-mb))]
out={};center={}
for i in range(4):
 for j in range(i+1,5):
  ans=prodmean([A,O,Wedge(i,j)]);out[f'{i}-{j}']={'interval':ans.out(10**22),'decimal':[float(ans.l),float(ans.u)]}
  ans=prodmean([A,O,Wcenter(i,j)]);center[f'{i}-{j}']={'interval':ans.out(10**22),'decimal':[float(ans.l),float(ans.u)]}
Wavg=[]
for j in range(4):Wavg.extend([(word,c/4)for word,c in Wedge(j,j+1)])
ans=prodmean([A,O,Wavg]);out['avg_adjacent']={'interval':ans.out(10**22),'decimal':[float(ans.l),float(ans.u)]}
Wavg=[]
for j in range(4):Wavg.extend([(word,c/4)for word,c in Wcenter(j,j+1)])
ans=prodmean([A,O,Wavg]);center['avg_adjacent']={'interval':ans.out(10**22),'decimal':[float(ans.l),float(ans.u)]}
print(json.dumps({'centered_E_gamma_A0_O_B_W':center,'q':[str(x)for x in qs],'nu':[str(x)for x in ns],'weights':[v.out()for v in weights],'E_gamma_A0_O_B_W':out},indent=2))
