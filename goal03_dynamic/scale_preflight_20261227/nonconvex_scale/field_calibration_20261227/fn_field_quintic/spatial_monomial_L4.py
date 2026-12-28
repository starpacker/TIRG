"""Unweighted spatial Abar and Bbar source L4 upper via Mehler at rho=3.
Formal cross-copy Isserlis covariance (not probability when rho=3), polynomial
identity equals sum 3^j chaos norm². No physical or new sample acquisition.
"""
from pathlib import Path
import sys,math,itertools,json
from collections import defaultdict
from fractions import Fraction as F
from math import factorial
import numpy as np
# Reuse exact Ball + phase and model definitions without executing full prior certificate.
src=(Path(__file__).parent/'quintic_spatial_mgf.py').read_text().split('PH=[ph(k)for k in W]')[0]
exec(src)
# Matrix ball arithmetic. Dot products use conservative gamma_(8n+16) < 2e-12
# (n<=123) plus propagated l1 entrywise uncertainty and absolute-underflow allowance.
MAT_EPS=1e-10
def mm(a,b):
 x=a.mag();y=b.mag();m=a.m@b.m
 r=(x@b.r+a.r@y+a.r@b.r+MAT_EPS*(x@y))*(1+MAT_EPS)+TINY
 return Ball(m,r)
def tran(a):return Ball(a.m.T,a.r.T)
def tsum(a):
 z=Ball(0)
 for k in range(len(a.m)):z=z+Ball(a.m[k],a.r[k])
 return z
def diagtrace(a):
 return tsum(Ball(np.diag(a.m),np.diag(a.r)))
def scalar(a):return Ball(a.m.reshape(-1)[0],a.r.reshape(-1)[0])
def rowdot(a,b):return scalar(mm(tran(a),b))
def exactarray(xs):
 ff=np.array([float(x)for x in xs]);rr=np.array([math.nextafter(float(abs(F.from_float(z)-x)),math.inf)for x,z in zip(xs,ff)])
 return Ball(ff,rr)
keyset={tuple(k)for k in W}
Bv=[F(-9*int(a@b),50)if tuple(a+b)in keyset else F(0)for a in W for b in W]
QB0=exactarray(Bv);QB0=Ball(QB0.m.reshape(N,N),QB0.r.reshape(N,N))
sv=exactarray(s);sv=Ball(sv.m[:,None],sv.r[:,None])
def S(a):return sv*Ball(a.m[::-1],a.r[::-1])
dv=exactarray(d);dv=Ball(dv.m[:,None],dv.r[:,None])
rho=3
def coeffadd(D,k,v):D[k]=D.get(k,Ball(0))+v
def pmul(A,B):
 D={}
 for (a,b,c,e),v in A.items():
  for (i,j,k,l),u in B.items():
   if a+i<=2 and b+j<=2 and c+k<=4 and e+l<=4:coeffadd(D,(a+i,b+j,c+k,e+l),v*u)
 return D
def powexp(log):
 D={(0,0,0,0):Ball(1)};last=D.copy()
 for k in range(1,5):
  last=pmul(last,log)
  for z,v in last.items():coeffadd(D,z,v*F(1,factorial(k)))
 return D
sigma=sum(di*di*si for di,si in zip(d,s));AA={4:F(1),2:14*v,0:19*v*v}
BB={6:F(1),4:6*delta+27*v,2:9*delta*delta+54*v*delta+162*v*v,0:27*v*delta*delta+162*v**3}
# Exact phase enclosures for each lag.
allPH=[ph(k)for k in W]
def run(j):
 phase=Ball(np.array([p.m[j]for p in allPH])[:,None],np.array([p.r[j]for p in allPH])[:,None])
 B=[QB0,QB0*phase*tran(phase)];l=[dv,dv*phase];V=[S(a)for a in l]
 P=[S(b)for b in B];log={}
 # Determinant log and quadratic-linear log expansion for all words of
 # up to 4 F-tilts; formal cross-covariance factor rho per copy transition.
 for k in range(1,5):
  for w in itertools.product((0,1),repeat=k):
   a=w.count(0);b=k-a
   if a>2 or b>2:continue
   edge=sum(w[i]!=w[i+1]for i in range(k-1))
   cyc=edge+(w[-1]!=w[0])
   z=P[w[0]]
   for w0 in w[1:]:z=mm(z,P[w0])
   coeffadd(log,(a,b,0,0),diagtrace(z)*F(2**(k-1)*rho**cyc,k))
   for e,f in itertools.product((0,1),repeat=2):
    z=V[f]
    for i,r in enumerate(w[::-1]):
     z=mm(B[r],z)
     if i<k-1:z=S(z)
    # v_e^T B S ... B v_f
    n=e+f;factor=F(2**(k-1)*rho**(edge+(e!=w[0])+(f!=w[-1])))
    coeffadd(log,(a,b,2-n,n),rowdot(V[e],z)*factor)
 E=powexp(log)
 c=rowdot(l[0],V[1]);cross=c*rho
 # base bivariate raw moments for formal covariance.
 GG={(0,0):Ball(1)}
 for k in range(1,9):
  for a in range(max(0,k-4),min(k,4)+1):
   b=k-a;z=Ball(0)
   if a:
    if a>=2:z=z+GG[a-2,b]*((a-1)*sigma)
    if b:z=z+GG[a-1,b-1]*cross*b
   elif b>=2:z=GG[0,b-2]*((b-1)*sigma)
   GG[a,b]=z
 val={}
 for a in (0,2,4):
  b=a;va=vb=F(1);z0=Ball(0)
  for (i,j,x,y),z in E.items():
   if i==j==2 and x<=a and y<=b:
    z0=z0+z*GG[a-x,b-y]*(va*vb*4*F(factorial(a),factorial(a-x))*F(factorial(b),factorial(b-y)))
  val[a]=z0
 return val,c
def bchaos(C):
 bs={j:sum((BB.get(k,F(0))*F(factorial(k),factorial(j)*2**((k-j)//2)*factorial((k-j)//2))*sigma**((k-j)//2)for k in range(j,7,2)),F(0))for j in (0,2,4,6)}
 tot=Ball(0);p=Ball(1)
 for j in range(7):
  if j in bs:tot=tot+p*(bs[j]**2*factorial(j)*rho**j)
  p=p*C
 return tot
A={a:Ball(0)for a in (0,2,4)}; B=Ball(0)
for j,n in enumerate(mult):
 aa,c=run(j)
 for a,z in aa.items():A[a]=A[a]+z*F(n,13**3)
 if j%10==0:print(j,[(k,float(v.m.real),float(v.r))for k,v in A.items()],flush=True)
def root(a):return math.nextafter(float(iv.sqrt(iv.mpf(float(a.upper()))).b),math.inf)
assert all(abs(z.m.imag)<=z.r for z in A.values())
res=dict(scope='strict unweighted source spatial monomial L4 vector Mehler',A_L4_upper={k:root(v)for k,v in A.items()},intervals={k:[float(v.lower()),float(v.upper())]for k,v in A.items()},lags=len(lags))
print(res,flush=True);(Path(__file__).parent/'SPATIAL_MONOMIAL_L4.json').write_text(json.dumps(res,indent=2)+'\n')
