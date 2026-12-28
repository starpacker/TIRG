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
 val=Ball(0)
 for a,va in AA.items():
  for b,vb in AA.items():
   for (i,j,x,y),z in E.items():
    if i==j==2 and x<=a and y<=b:
     val=val+z*GG[a-x,b-y]*(va*vb*4*F(factorial(a),factorial(a-x))*F(factorial(b),factorial(b-y)))
 return val,c
def bchaos(C):
 bs={j:sum((BB.get(k,F(0))*F(factorial(k),factorial(j)*2**((k-j)//2)*factorial((k-j)//2))*sigma**((k-j)//2)for k in range(j,7,2)),F(0))for j in (0,2,4,6)}
 tot=Ball(0);p=Ball(1)
 for j in range(7):
  if j in bs:tot=tot+p*(bs[j]**2*factorial(j)*rho**j)
  p=p*C
 return tot
A=Ball(0);B=Ball(0)
for j,n in enumerate(mult):
 a,c=run(j);b=bchaos(c);A=A+a*F(n,13**3);B=B+b*F(n,13**3)
 if j%10==0:print(j,float(A.m.real),float(A.r),flush=True)
def root(a):return math.nextafter(float(iv.sqrt(iv.mpf(float(a.upper()))).b),math.inf)
assert abs(A.m.imag)<=A.r and abs(B.m.imag)<=B.r
# Independent exact rational single-point expectation of F² A(M).
# The quadratic Gaussian tilt polynomial for lambda² is exact at lag0.
S0=[1/(F(int(k))+F(18,10))for k in K]
b=[[Bv[i*N+j]for j in range(N)]for i in range(N)]
F0=sum(b[i][N-1-i]*S0[i]for i in range(N))
tr2=sum((b[N-1-i][j]*b[N-1-j][i]*S0[i]*S0[j]for i in range(N)for j in range(N)),F(0))
m=[S0[i]*d[i]for i in range(N)]
u1=sum((m[i]*b[i][j]*m[j]for i in range(N)for j in range(N)),F(0))
bm=[sum((b[i][j]*m[j]for j in range(N)),F(0))for i in range(N)]
u2=2*sum((bm[i]*S0[i]*bm[N-1-i]for i in range(N)),F(0))
# exp( lambda(F0+u1 t²) + lambda²(tr2+u2 t²) )
factors={0:tr2+F0*F0/2,2:u2+F0*u1,4:u1*u1/2}
def gmoment(k):return F(factorial(k),2**(k//2)*factorial(k//2))*sigma**(k//2)if k%2==0 else F(0)
meanA=sum((x*2*z*F(factorial(a),factorial(a-j))*gmoment(a-j)for a,x in AA.items()for j,z in factors.items()if j<=a),F(0))
# rho=0 formal independent copies must give mean² for every lag and B analog.
rho=0
for j in (0,1,31,83):
 a,c=run(j);b0=bchaos(c);assert F.from_float(float(a.lower()))<=meanA**2<=F.from_float(float(a.upper()))
 meanB=sum((v*gmoment(k)for k,v in BB.items()),F(0))
 assert F.from_float(float(b0.lower()))<=meanB**2<=F.from_float(float(b0.upper()))
rho=3
# Bbar Wick norm second independent exact rational Fourier convolution mod13.
spec={tuple(int(x)%13 for x in k):d[i]*d[i]*S0[i]for i,k in enumerate(W)};pw={(0,0,0):F(1)}
bs={j:sum((BB.get(k,F(0))*F(factorial(k),factorial(j)*2**((k-j)//2)*factorial((k-j)//2))*sigma**((k-j)//2)for k in range(j,7,2)),F(0))for j in (0,2,4,6)}
ref=F(0)
for j in range(7):
 if j in bs:ref+=pw.get((0,0,0),F(0))*bs[j]**2*factorial(j)*3**j
 if j==6:break
 pn=defaultdict(F)
 for p,c in pw.items():
  for q,z in spec.items():pn[tuple((a+b)%13 for a,b in zip(p,q))]+=c*z
 pw=pn
assert F.from_float(float(B.lower()))<=ref<=F.from_float(float(B.upper()))
z=dict(A_L4_upper=root(A),B_L4_upper=root(B),rho0_checks=4,meanA_exact=float(meanA),meanB_exact=float(meanB),B_cross_rational_exact=float(ref),A_variance_interval=[float(A.lower()),float(A.upper())],B_variance_interval=[float(B.lower()),float(B.upper())],
 scope='unweighted global source spatial Abar/Bbar vector Mehler upper; no observed data',
 lags=len(lags),matmul_guard=MAT_EPS)
print(z,flush=True);(Path(__file__).parent/'SPATIAL_L4.json').write_text(json.dumps(z,indent=2)+'\n')
