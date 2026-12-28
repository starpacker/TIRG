"""R5 even passive Gibbs exact second/third centered log moments.
No physical acquisitions. Original finite Fourier modes, rational params.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import factorial
from mpmath import iv
from pathlib import Path
import json,math,sys
iv.dps=45
P=Path(__file__).parent
W=tuple(k for k in product(range(-5,6),repeat=3)if sum(x*x for x in k)<=25)
K=tuple(9*sum(x*x for x in k)for k in W);N=len(W);assert N==515
r=F('-1.9815948315247183');u=F(5,3)
def I(x):return iv.mpf(x.numerator)/x.denominator
def lo(x):return math.nextafter(float(x.a),-math.inf)
def hi(x):return math.nextafter(float(x.b),math.inf)
def cached(c):
 s=[1/(F(k)+c)for k in K];m=sum(s);v2=sum(x*x for x in s);v3=sum(x**3 for x in s)
 # Merge modes with same K only when obtaining rational coefficients, preserve each site.
 # Direct 515² rational convolution: implement common denominator integers.
 from math import lcm
 D=lcm(*(x.denominator for x in s));ns=[int(x*D)for x in s];C=defaultdict(int);T=defaultdict(int)
 for i,p in enumerate(W):
  a=ns[i]
  for j,q in enumerate(W):
   k=(p[0]+q[0],p[1]+q[1],p[2]+q[2]);z=a*ns[j];C[k]+=z;T[k]+=a*z
 A=F(sum(x*x for x in C.values()),D**4);B=F(sum(x**3 for x in C.values()),D**6);D0=F(sum(x*T[k]for k,x in C.items()),D**5)
 det=I(F(1))
 for k in K:det*=I(F(k)+c)
 return m,v2,v3,A,B,D0,det
def moments(c,a,p,tab):
 m,h2,h3,S2,S3,C0,det=tab[c];uq=p*u
 A=(c+(p-1)*a-p*r)/2;b=A-uq*m/4;d=A*m-uq*m*m/8
 v2=2*b*b*h2+uq*uq*S2/24;v3=8*b**3*h3-3*b*b*uq*h2*h2+b*uq*uq*C0-uq**3*S3/8
 M=6*max(F(0),A)**2/uq-d;pre=iv.sqrt(tab[a][-1]/det)*iv.exp(I(d))
 return dict(v2=v2,v3=v3,M=M,pre=pre,b=b,uq=uq,d=d)
def lower(z,t=F(0)):
 v2,v3=z['v2'],z['v3'];return z['pre']*iv.exp(I(t))*I(1-t+(v2+t*t)/2+(v3-3*t*v2-t**3)/6)
def upper2(z):
 M=I(z['M']);k=(iv.exp(M)-1-M)/(M*M) if z['M'] else iv.mpf(1)/2
 return z['pre']*(1+k*I(z['v2']))
def run():
 refs=[F(j,2)for j in range(2,19)];targets=[F(j,2)for j in range(3,11)];table={c:cached(c)for c in set(refs+targets)}
 rows=[]
 for a in targets:
  L=[(lower(moments(c,a,1,table),t),c,t)for c in refs for t in (F(0),F(-1,2),F(-1),F(-3,2),F(-2))]
  U=[(upper2(moments(c,a,2,table)),c)for c in refs]
  l,c1,t=max(L,key=lambda z:lo(z[0]));q,c2=min(U,key=lambda z:hi(z[0]));cv=iv.sqrt(q/l**2-1)
  z1=moments(c1,a,1,table);z2=moments(c2,a,2,table)
  row=dict(target=float(a),norm_lower=lo(l),second_upper=hi(q),CV_upper=hi(cv),ref1=float(c1),ref2=float(c2),shift=float(t),L2var=float(z2['v2']),L3=float(z2['v3']),M=float(z2['M']))
  rows.append(row);print(row,flush=True)
 (P/'R5_MOMENT23.json').write_text(json.dumps(dict(scope='exact Gaussian second third moments, old global Taylor comparator; even R5 passive only',rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
