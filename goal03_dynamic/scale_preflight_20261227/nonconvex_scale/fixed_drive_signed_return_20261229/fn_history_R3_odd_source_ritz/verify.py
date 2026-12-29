"""Actual R3 odd-charge source Krylov/Poisson ledger, no physical integrations.
Reuses exact true quartic IBP/Schur intervals; Gaussian only analytic comparator."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
from math import factorial,isqrt
import contextlib,io,hashlib,json
import sympy as sy
root=Path(__file__).resolve().parent.parent
# Import definitions of verified Bochner quartic helper without executing its output loops.
src=root/'fn_history_R3_passive_gram_all/bochner.py'
env={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):
 exec(src.read_text().split('N=len(pairs);ia=')[0],env)
rr=env['rr'];W=env['W'];WS=env['WS'];PL=env['PL'];PU=env['PU'];quartic=env['quartic'];canonical=env['canonical'];s=env['s'];sr=env['sr'];add=env['add'];neg=env['neg'];sub=env['sub']
q=(2,2,0);a=(1,0,0);b=(1,1,0);c=(1,2,0)
K=lambda p:9*sum(x*x for x in p)
def Bquad(p,l):
 out=defaultdict(F)
 for i,j in [(p,l),(l,p)]:
  for k in W:
   t=sub(i,k)
   if t in WS:
    out[tuple(sorted((j,k,t)))]+=-K(k)-K(t)
 return {w:v for w,v in out.items()if v}
def AX():
 out=defaultdict(F);out[(q,)]+=K(q)+1
 for p in W:
  for l in W:
   r=sub(sub(q,p),l)
   if r in WS:out[tuple(sorted((p,l,r)))]+=F(1,6)
 return dict(out)
basis=[{(q,):F(1)},Bquad(a,c),Bquad(b,b),AX()]
names=['X_2b','B_J(X_aX_c)','B_J(X_b^2)','A X_2b']
def deriv(p,k):
 out=defaultdict(F)
 for w,v in p.items():
  n=w.count(k)
  if n:
   l=list(w);l.remove(k);out[tuple(l)]+=n*v
 return out
def ordinary_moment(roots):
 assert all(sum(p[k]for p in roots)==0 for k in range(3))
 if len(roots)==0:return F(1),F(1)
 if len(roots)==2:
  p,q0=roots;assert p==neg(q0);return PL[p],PU[p]
 if len(roots)==4:return quartic(canonical(roots))
 raise ValueError('unpaid moment')
def pairing(p,q0):
 lo=hi=F(0)
 for w,v in p.items():
  for z,u in q0.items():
   l,h=ordinary_moment(tuple(sorted(neg(k)for k in w))+z);coef=v*u
   if coef>=0:lo+=coef*l;hi+=coef*h
   else:lo+=coef*h;hi+=coef*l
 return lo,hi
grads=[[deriv(p,k)for k in W]for p in basis[:3]]
N=len(basis);Km=[[None]*3 for _ in range(3)]
for i in range(3):
 for j in range(i,3):
  lo=hi=F(0)
  for p,z in zip(grads[i],grads[j]):
   l,h=pairing(p,z);lo+=l;hi+=h
  Km[i][j]=Km[j][i]=(lo,hi)
# true cross X_q with Bf,Bg via static quartic, actual <X_q,A X_q>=1.
overlap=[pairing(basis[0],basis[i]) for i in [1,2]]
assert Km[0][0]==(F(1),F(1))
# Gaussian normal-order and W-weight matrix for source Gram lower.
def wickpoly(p):
 out=defaultdict(F)
 for w,v in p.items():
  out[w]+=v
  if len(w)==3:
   for i,j in combinations(range(3),2):
    if w[i]==neg(w[j]):out[(w[3-i-j],)]+=v*s(w[i])
 return {w:v for w,v in out.items()if v}
wb=[wickpoly(p) for p in basis]
def conj(w):return tuple(sorted(neg(p)for p in w))
def norm(w):
 z=F(1)
 for p,m in Counter(w).items():z*=factorial(m)*s(p)**m
 return z
@lru_cache(None)
def wickprod(A,B):
 if not A:return ((B,F(1)),)
 p=A[0];a=A[1:];out=defaultdict(F)
 for w,v in wickprod(a,B):out[tuple(sorted((p,)+w))]+=v
 for j,q0 in enumerate(B):
  if q0==neg(p):
   for w,v in wickprod(a,B[:j]+B[j+1:]):out[w]+=s(p)*v
 return tuple(out.items())
m=F(5,2);sig=sum(s(p)for p in W);d=1-m+sig/2
# E[normal-ordered word Wpot] only ranks 2 and 4.
def Wmoment(w):
 if len(w)==2:
  assert w[0]==neg(w[1]);return d*s(w[0])**2
 if len(w)==4:
  assert all(sum(p[k]for p in w)==0 for k in range(3))
  v=F(1)
  for p in w:v*=s(p)
  return v
 return F(0)
G=sy.zeros(N,N);MW=sy.zeros(N,N)
for i in range(N):
 for j in range(i,N):
  gij=sum(v*wb[j].get(w,0)*norm(w)for w,v in wb[i].items());wval=F(0)
  if i<3 and j<3:
   for w,v in wb[i].items():
    for z,u in wb[j].items():
     for r,k in wickprod(conj(w),z):
      if len(r) in (2,4):wval+=v*u*k*Wmoment(r)
  G[i,j]=G[j,i]=sy.Rational(gij);MW[i,j]=MW[j,i]=sy.Rational(wval)
assert G.is_positive_definite
Z=G[:3,:3].inv()*MW[:3,:3];tf=sy.trace(Z*Z);assert tf>=0
def Fr(x):return F(int(x.p),int(x.q))
def sqrtup(x,n=10**10):return F(isqrt(x.numerator*n*n//x.denominator)+1,n)
def expupper(x,n=50):
 t=F(1);v=t
 for k in range(1,n+1):t*=x/k;v+=t
 assert x<n+2
 return v+t*x/(n+1)/(1-x/(n+2))
cw=sqrtup(Fr(tf));assert cw<50
# actual prior density normalization upper1.045, same comparator.
factor=1/(F(1045,1000)*expupper(cw))
gap=F(39)
# upper actual source Gram diagonal via true gap. Lower via Jensen globally.
lowG=[factor*Fr(G[i,i]) for i in range(3)]
upG=[Km[i][i][1]/gap for i in range(3)]
# Improve diagonal Xq with actual P, and A Xq via exact Bochner entry Hess.
lowG[0]=PL[q];upG[0]=PU[q]
lowG.append(F(K(q)+1)+rr['zL']/2);upG.append(F(K(q)+1)+rr['zU']/2)
# 1D true low odd Poisson Ritz coefficient (Xq, A Xq)=1.
# Residual B_i - ell_i AXq, where ell_i interval true <Xq,B_i>.
# L2 norm via Gaussian norm (actual density<9.665), maximum convex quadratic
# at interval endpoints. Source negative norm residual ≤ L2/sqrt(39).
def gamma_residual_sq(i,ell):
 return Fr(G[i,i]-2*sy.Rational(ell)*G[i,3]+sy.Rational(ell*ell)*G[3,3])
resnorm=[]
for i,(lo,hi) in zip([1,2],overlap):
 resnorm.append(sqrtup(F(9665,1000)*max(gamma_residual_sq(i,lo),gamma_residual_sq(i,hi))))
prod_iv=[x*y for x in overlap[0]for y in overlap[1]]
lowprobe=(min(prod_iv),max(prod_iv))
poisson_fee=resnorm[0]*resnorm[1]/gap
# Source diagonal negative norm lower from variational X_q projection and
# actual self-Rayleigh; upper by true gap and Dirichlet.
negdiag=[]
for i,(lo,hi) in zip([1,2],overlap):
 mind=0 if lo<=0<=hi else min(abs(lo),abs(hi))
 negdiag.append((max(F(mind)**2,lowG[i]**2/Km[i][i][1]),Km[i][i][1]/gap**2))
directcaps=[]
for i,(lo,hi) in zip([1,2],overlap):
    z=[upG[i]-2*ell*k+ell**2*upG[3] for ell in [lo,hi] for k in Km[i][0]]
    directcaps.append(sqrtup(max(z)))
directfee=directcaps[0]*directcaps[1]/gap
psdfee=sqrtup((negdiag[0][1]-min(abs(overlap[0][0]),abs(overlap[0][1]))**2)*(negdiag[1][1]-min(abs(overlap[1][0]),abs(overlap[1][1]))**2))
bestfee=min(poisson_fee,directfee,psdfee)
# True single-probe time Ritz has scalar P_q, D=1, overlaps above.
# P_q > h, so P^-1 exp(-h/P) decreases over its actual interval.
h=F(1,250);assert PL[q]>h
def expivneg(x,n=12):
 t=F(1);z=t;prev=z
 for k in range(1,n+1):t*=(-x)/k;prev=z;z+=t
 assert n%2==0 and x<n
 return prev,z
timeprobe=(lowprobe[0]/PU[q]*expivneg(h/PU[q])[0],lowprobe[1]/PL[q]*expivneg(h/PL[q])[1])
# Actual odd Ritz largest eigenvalue <= trace(G_mu^-1 K_mu)
# <= trace(Ggamma^-1 K_mu)/factor; evaluate signed exact K interval trace.
Ginv=G[:3,:3].inv();traceup=F(0)
for i in range(3):
 for j in range(3):
  z=Fr(Ginv[i,j]);traceup+=z*(Km[j][i][1]if z>=0 else Km[j][i][0])
ritzcap=traceup/factor
def outward(x,up=False,n=16):
 D=10**n;num=(-(-x.numerator*D//x.denominator)if up else x.numerator*D//x.denominator)
 sg='-'if num<0 else '';mag=abs(num);return sg+str(mag//D)+'.'+str(mag%D).zfill(n)
def iv(l,u):return[outward(l),outward(u,True)]
out={'scope':'actual passive R3 charge-q=2b odd physical B_J source block; not weak arrow/T1','basis':names,'monomial_counts':[len(p)for p in basis],'exact_true_Dirichlet_intervals_first3':[[iv(*Km[i][j])for j in range(3)]for i in range(3)],'actual_Xq_source_overlap':[iv(*z)for z in overlap],'gauss_Gram':[[float(G[i,j])for j in range(N)]for i in range(N)],'gauss_W_weight_matrix_first3':[[float(MW[i,j])for j in range(3)]for i in range(3)],'actual_Gram_lower_factor_first3':float(factor),'weight_generalized_eigen_upper':float(cw),'actual_Gram_diag':[iv(l,u)for l,u in zip(lowG,upG)],'true_odd_gap':39,'actual_Hminus1_diag_Bf_Bg':[iv(*z)for z in negdiag],'actual_one_probe_Poisson_cross':iv(*lowprobe),'actual_Poisson_residual_caps':[float(v)for v in resnorm],'actual_Poisson_cross_fee':float(poisson_fee),'actual_full_Poisson_cross_bound':iv(lowprobe[0]-poisson_fee,lowprobe[1]+poisson_fee),'dependencies':{str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest()for p in [src,root/'fn_history_R3_passive_gram_all/LEDGER.json',root/'tirg_actual_passive_charge_schur_moments/refine.py']}}
out['actual_refined_Poisson_cross']={'true_direct_residual_caps':[float(x)for x in directcaps],'direct_fee':float(directfee),'PSD_fee':float(psdfee),'best_full_interval':iv(lowprobe[0]-bestfee,lowprobe[1]+bestfee)}
out['actual_one_probe_time_Ritz_cross_h']=iv(*timeprobe)
out['actual_odd_Ritz_eigenvalue_interval']=['39',outward(ritzcap,True)]
assert Km[0][1][1]<0 and Km[0][2][1]<0 and Km[1][2][0]>0
assert overlap[0][1]<0 and overlap[1][1]<0 and lowprobe[0]>0
print(json.dumps(out,indent=2))
