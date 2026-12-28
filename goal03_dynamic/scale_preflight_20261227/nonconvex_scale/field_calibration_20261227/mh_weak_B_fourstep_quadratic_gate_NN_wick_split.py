"""Deterministic first-order proposal residual r for 3 frozen charged legs.
Exact Gaussian polynomial norms plus actual cubic mean perturbation bound.
No new acquisitions, no claim full K error.
"""
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import product
from math import factorial,comb,nextafter,inf
from pathlib import Path
from mpmath import iv
import json
from mh_augmented_direction_covariance import W,K,ix
iv.dps=50;N=123;h=F(1,1000);a0=F(7,10);s=[1/(F(int(k))+F(9,5))for k in K];vr=s+[2*h]*N
Q=[F(int(k)+1)for k in K];d0=[1-h*q for q in Q];D=[1-h*(q+a0)for q in Q]
modes=[tuple(map(int,w))for w in W];idx={k:i for i,k in enumerate(modes)}
def I(x):
 x=F(x);return iv.mpf(x.numerator)/iv.mpf(x.denominator)
def up(x):return nextafter(float(x.b),inf)
def lo(x):return nextafter(float(x.a),-inf)
def zeros():return defaultdict(lambda:I(0))
def add(t,q):return tuple(p+r for p,r in zip(t,q))
def sub(t,q):return tuple(p-r for p,r in zip(t,q))
def rev(i):return i//N*N+122-i%N
def addraw(A,t,c):A[tuple(sorted(t))]+=c
# r_i=.7 x_i-Π(x^3)_i/6
def rpoly(k):
 R=defaultdict(F);R[(k,)]=a0
 for p in range(N):
  for q in range(N):
   j=idx.get(sub(sub(modes[k],modes[p]),modes[q]))
   if j is not None:addraw(R,(p,q,j),-F(1,6))
 return R
def rp(p,q):
 A=defaultdict(F)
 for t,c in rpoly(q).items():addraw(A,(p,)+t,c*D[p])
 for t,c in rpoly(p).items():addraw(A,(q,)+t,c*D[q])
 return A
def substitute(A):
 B=defaultdict(F)
 for t,c in A.items():
  for flags in product((False,True),repeat=len(t)):
   v=c;key=[]
   for i,f in zip(t,flags):
    v*=1 if f else d0[i];key.append(i+N if f else i)
   addraw(B,key,v)
 return {t:c for t,c in B.items()if c}
def wick(A):
 B=defaultdict(F)
 def rec(t,left,c):
  if not t:addraw(B,left,c);return
  x=t[0];rec(t[1:],left+(x,),c)
  for j,y in enumerate(t[1:]):
   if rev(x)==y:rec(t[1:j+1]+t[j+2:],left,c*vr[x])
 for t,c in A.items():
  if c:rec(t,(),c)
 return {t:c for t,c in B.items()if c}
def norms(A):
 B=defaultdict(F)
 for t,c in wick(A).items():
  nrm=c*c
  for i in t:nrm*=vr[i]
  for j in Counter(t).values():nrm*=factorial(j)
  d=sum(i<N for i in t);B[d,len(t)-d]+=nrm
 return B
# exact flattening tensor substituting actual mean e=-hΠx³/6 for one noise.
R={(0,0,0):F(1)};cs=[R];cov={p:v for p,v in zip(modes,s)}
for k in range(3):
 C=defaultdict(F)
 for p,v in cs[-1].items():
  for q,w in cov.items():C[add(p,q)]+=v*w
 cs.append(C)
Op={};sig=iv.sqrt(I(2*h))
for g in (1,3):
 coef=(I(h*sum(s)/2)if g==1 else I(h/6))/sig
 for r in range(g+1):
  mx=max(v*sum((w for q,w in cs[r].items()if sub(p,q)in idx),F(0))for p,v in cs[g-r].items())
  Op[g,r]=coef*iv.sqrt(I(mx))
def shift(P):
 Z=zeros()
 for (d,H),nrm in P.items():
  if H==0:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r
    fac=I(H*factorial(r)*comb(d,r)*comb(g,r))*iv.sqrt(I(F(factorial(j)*factorial(H-1),factorial(d)*factorial(H))))
    Z[j,H-1]+=nrm*Op[g,r]*fac
 return Z
def fourth(deg):
 Z=zeros()
 for d,v in deg.items():
  for e,w in deg.items():
   for r in range(min(d,e)+1):
    j=d+e-2*r;c=I(factorial(r)*comb(d,r)*comb(e,r))*iv.sqrt(I(F(factorial(j),factorial(d)*factorial(e))))
    Z[j]+=c*iv.sqrt(v*w)
 return iv.sqrt(iv.sqrt(sum((v*v for v in Z.values()),I(0))))
cap=iv.exp(I(F(24,25)))/I('0.9037998246297136')
def calc(A):
 src=norms(A);ref=substitute(A);dif=dict(ref)
 for t,c in A.items():dif[t]=dif.get(t,F(0))-c
 diff=norms(dif);D1={k:iv.sqrt(I(v))for k,v in diff.items()}
 y={k:iv.sqrt(I(v))for k,v in norms(ref).items()}
 Z=zeros();Z.update(D1);shifts=[]
 for j in range(1,max(len(t)for t in A)+1):
  y={k:v/I(j)for k,v in shift(y).items()}
  shifts.append(up(iv.sqrt(sum((v*v for v in y.values()),I(0)))))
  for k,v in y.items():Z[k]+=v
 norm=iv.sqrt(sum((v*v for v in Z.values()),I(0)))
 srcdeg=defaultdict(F)
 for (d,H),v in src.items():assert H==0;srcdeg[d]+=v
 src2=iv.sqrt(I(sum(src.values())));src4=fourth({k:I(v)for k,v in srcdeg.items()})
 sqrtD=I(h)*iv.sqrt(cap/I(2))*norm
 return dict(source_L2_gaussian=up(src2),source_L4_gaussian=up(src4),actual_mu_det_L2=up(I(h)*iv.sqrt(cap)*src2),actual_mu_det_L4=up(I(h)*iv.sqrt(iv.sqrt(cap))*src4),reference_difference_gauss_L2=up(iv.sqrt(I(sum(diff.values())))),shift_Taylor_bounds=shifts,actual_difference_gauss_L2=up(norm),actual_sqrt_Dirichlet_det=up(sqrtD),actual_Dirichlet_det=up(sqrtD**2))

# Additional actual primal residual gates, exact local log and N^2 vector
# chaos products as separate rigorously directed upper prices.
from collections import defaultdict
def read(p):return json.loads(Path(p).read_text(),parse_float=F)
def merge(A,B):
 R=zeros();R.update(A)
 for k,v in B.items():R[k]+=v
 return R
def prod(A,B):
 Z=zeros()
 for (d,H),v in A.items():
  for (e,M),w in B.items():
   for r in range(min(d,e)+1):
    for q in range(min(H,M)+1):
     j=d+e-2*r;k=H+M-2*q
     c=I(factorial(r)*comb(d,r)*comb(e,r)*factorial(q)*comb(H,q)*comb(M,q))*iv.sqrt(I(F(factorial(j)*factorial(k),factorial(d)*factorial(e)*factorial(H)*factorial(M))))
     Z[j,k]+=c*v*w
 return Z
def scale(A,c):
 return {k:v*I(c)for k,v in A.items()}
def L2(A):return iv.sqrt(sum((v*v for v in A.values()),I(0)))
def L4(A):
 # exact joint-chaos grade products, preserving overlap of source and noise.
 return iv.sqrt(L2(prod(A,A)))
def physical(A):return iv.sqrt(cap)*L2(A),iv.sqrt(iv.sqrt(cap))*L4(A)
def actual(P):
 Z=zeros();Z.update(P)
 for j in range(1,max(H for d,H in P)+1):
  P={k:v/I(j)for k,v in shift(P).items()};Z=merge(Z,P)
 return Z
def extract(rows):return {(r['d'],r['H']):iv.sqrt(I(r['norm2_upper']*(1+F(1,10**6))))for r in rows}
log=read('MH_WEAK_B_FOURSTEP_LOG_LOCAL.json');ell=actual(extract(log['ell']));ell0={k:v for k,v in ell.items()if k[1]==0}
ellgrad=[actual(extract(r))for r in log['derivatives']]
# N_y=Π y³/6 vector normal chaos; source y_l=d0 x+eta.
def conv(a,b):
 C=defaultdict(F)
 for p,v in a.items():
  for q,w in b.items():C[add(p,q)]+=v*w
 return C
def cs3(v):return conv(conv(v,v),v)
sx={p:v for p,v in zip(modes,s)};syx={p:v*d for p,v,d in zip(modes,s,d0)};sm={p:v*d*d for p,v,d in zip(modes,s,d0)};se={p:2*h for p in modes}
Sx=sum(s);Sy=sum(sm.values())+sum(se.values());sy=defaultdict(F,sm)
for k,v in se.items():sy[k]+=v
def inside(a):return sum(a.get(k,F(0))for k in modes)
Cmix={(0,0):{(0,0,0):F(1)},(1,0):sm,(0,1):se}
for k in (2,3):
 for d in range(k+1):
  H=k-d;Cmix[d,H]=conv(Cmix[d-1,H],sm)if d else conv(Cmix[d,H-1],se)
NY={(1,0):iv.sqrt(I(Sy*Sy*sum(sm.values())/4)),(0,1):iv.sqrt(I(Sy*Sy*sum(se.values())/4))}
for d in range(4):
 H=3-d;NY[d,H]=iv.sqrt(I(F(comb(3,d)**2*factorial(d)*factorial(H),36)*inside(Cmix[d,H])))
Nshift=zeros();P=NY
for j in (1,2,3):
 P={k:v/I(j)for k,v in shift(P).items()};Nshift=merge(Nshift,P)
# Reference vector sum/diff, exact H0 source covariance, same H>0.
def Nyx(sign):
 Z={k:v for k,v in NY.items()if k[1]>0}
 Z[1,0]=iv.sqrt(I(sum(s[i]*(Sy*d0[i]+sign*Sx)**2 for i in range(N))/4))
 Z[3,0]=iv.sqrt(I((inside(cs3(sm))+inside(cs3(sx))+2*sign*inside(cs3(syx)))/6))
 return merge(Z,Nshift)
Nplus=Nyx(1);Ndiff=Nyx(-1);ellN=scale(prod(Nplus,Ndiff),h/4)
# N² derivative exact coefficient -h/4 Π(y² N(y)).
# Pointwise N_y chaos norms = spatial L2 norm by translation invariance,
# combine y² field (source/eta linear) and N_y. e actual shift input same.
yfield=actual({(1,0):iv.sqrt(I(sum(sm.values()))),(0,1):iv.sqrt(I(sum(se.values())))})
# upper chaos norms product for y², valid point norm at any position.
Nactual=merge(NY,Nshift)
Ngrad=scale(prod(prod(yfield,yfield),Nactual),h/4)
# construct U=a−E_q a and exact deterministic h*r bounds as low source polynomials
def Npoly(k):
 R=defaultdict(F)
 for p in range(N):
  for q in range(N):
   j=idx.get(sub(sub(modes[k],modes[p]),modes[q]))
   if j is not None:addraw(R,(p,q,j),F(1,6))
 return R
def nrm(A):return {k:iv.sqrt(I(v))for k,v in norms(A).items()}
def U_b_raw(k):
 A=Npoly(k);A[(k,)]+=Q[k];return {t:c*h for t,c in A.items()}
def U_b(k):return nrm(U_b_raw(k))
def U_a_raw(p,q):
 A=defaultdict(F);A[tuple(sorted((p,q)))]=1-d0[p]*d0[q]
 for t,c in Npoly(q).items():addraw(A,(p,)+t,c*h*d0[p])
 for t,c in Npoly(p).items():addraw(A,(q,)+t,c*h*d0[q])
 return A
def U_a_tail(p,q):return scale(prod(nrm(Npoly(p)),nrm(Npoly(q))),h*h)
def U_a(p,q):return merge(nrm(U_a_raw(p,q)),U_a_tail(p,q))
def mean_mode(k):return merge({(1,0):I(d0[k])*iv.sqrt(I(s[k]))},scale(nrm(Npoly(k)),h))


rho=read('MH_WEAK_B_FOURSTEP_RHO_MOMENTS.json');score=read('MH_WEAK_B_FOURSTEP_QUADRATIC_SCORE_MOMENT_GRID.json')
cam=[idx[(1,0,0)],idx[(1,1,0)],idx[(-2,-1,0)]]
rows=[]
for l,r in enumerate(cam):
 p,q=cam[(l+1)%3],cam[(l+2)%3]
 A=defaultdict(F)
 for t,c in Npoly(q).items():addraw(A,(p,)+t,c*h*d0[p])
 for t,c in Npoly(p).items():addraw(A,(q,)+t,c*h*d0[q])
 lam=sum(s)/2
 A[tuple(sorted((p,q)))]-=h*lam*(d0[p]+d0[q])
 BB=Npoly(r);BB[(r,)]-=lam;B=scale(nrm(BB),h)
 U=[nrm(A),B];tail=scale(prod(nrm(Npoly(p)),nrm(Npoly(q))),h*h)
 H=[{(2,0):I(h*lam*(d0[p]+d0[q]))*iv.sqrt(I(s[p]*s[q]))},{(1,0):I(h*lam)*iv.sqrt(I(s[r]))}]
 def bounds(P):
  f2=iv.sqrt(cap)*L2(P);f4=iv.sqrt(iv.sqrt(cap))*L4(P)
  # rho∞ ≤ .955 exactly; both own-source rho4 and U4 for L2
  p2=min(I(F(955,1000))*f2,I(rho['rho_L4'])*f4,key=lambda x:float(x.b))
  return dict(U_L2=up(f2),U_L4=up(f4),rhoU_L2=up(p2),rhoU_L4=up(I(F(955,1000))*f4))
 rows.append(dict(leg=l,a_N=bounds(U[0]),b_N=bounds(U[1]),a_H=bounds(H[0]),b_H=bounds(H[1]),a_tail=bounds(tail)))
 print(rows[-1],flush=True)
cs=list(map(F,('-.32214523903207487','.055769820959041455','-.9450461216465383')))
def interp(p,z):
 a=4*z-1
 return I(p['rhoU_L2'])**I(a)*I(p['rhoU_L4'])**I(1-a)
out={}
for name,key in [('J','T'),('combined','TH')]:
 tot={}
 for u,v in [('a_N','b_N'),('a_H','b_H'),('a_N','b_H'),('a_H','b_N')]:
  Z=I(0)
  for l,R in enumerate(rows):
   da=D[cam[(l+1)%3]]*D[cam[(l+2)%3]];db=D[cam[l]];c=I(abs(cs[l])*(2+da+db))
   best=iv.mpf('+inf')
   for t in score:
    p=t['p'];s0=1-F(1,p);lo=max(F(1,4),s0-F(1,2));hi=min(F(1,2),s0-F(1,4))
    for j in range(101):
     z=lo+(hi-lo)*F(j,100);w=s0-z
     vv=I(t[key])*interp(R[u],z)*interp(R[v],w)
     if vv.b<best.b:best=vv
   Z+=c*best
  tot[u+'_'+v]=up(Z)
 out[name]=tot
res=dict(scope='strict generic actual rho gate nonlinear×nonlinear, split N into exact degree1 and degree3 Wick, true K contraction and directed Holder scan',rows=rows,prices=out)
Path('MH_WEAK_B_FOURSTEP_QUADRATIC_GATE_NN_WICK_SPLIT.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
