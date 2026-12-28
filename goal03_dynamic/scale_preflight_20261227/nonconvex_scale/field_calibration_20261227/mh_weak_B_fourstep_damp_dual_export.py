"""Export already frozen 8351 ordinary charged J dual trials, no refit."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from mpmath import mp
import hashlib,json,numpy as np
from mh_weak_B_four_step_charged import sectors,feat_sector,v
from mh_augmented_direction_covariance import K,state
mp.dps=60
N=123;V=[1/(F(int(k))+F(17,10))for k in K]
C=[F('-.32214523903207487'),F('.055769820959041455'),F('-.9450461216465383')]
def M(x):
 q=F(x);return mp.mpf(q.numerator)/q.denominator
def root(x):return mp.sqrt(M(x))
A=np.load('MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');from scipy.linalg import solve
rows=[]
def poly(co,S,odd,scale,weight=F(1)):
 R=defaultdict(lambda:mp.mpf(0));B=defaultdict(lambda:mp.mpf(0))
 def append(t,c):
  t=tuple(sorted(map(int,t)));R[t]+=c;B[t]+=abs(c)
 if not odd:
  for t,z in zip(S['pairs'],co):append(t,M(F(float(z))*weight)*scale/root(V[t[0]]*V[t[1]]))
 else:
  r=S['rid'];append((r,),M(F(float(co[0]))*weight)*scale/root(V[r]))
  for j,z in enumerate(co[1:]):
   start,n=int(S['starts'][j]),int(S['counts'][j]);group=S['triples'][start:start+n]
   for t,m in Counter(map(lambda z:tuple(sorted(map(int,z))),group)).items():
    c=M(F(float(z))*weight*F(m,n))*scale
    append(t,c/root(V[t[0]]*V[t[1]]*V[t[2]]))
    for i in range(3):
     j0,k0=(i+1)%3,(i+2)%3
     if t[j0]+t[k0]==122:append((t[i],),-c/root(V[t[i]]))
 return {t:(z,B[t])for t,z in R.items()if z or B[t]}
def ev(P,x):return sum(complex(z)*np.prod(x[list(t)])for t,(z,m)in P.items())
validation=[]
for l,S in enumerate(sectors):
 p,q=map(int,S['pairs'][S['ia']]);r=int(S['rid']);scale=[root(V[p]*V[q]),root(V[r])]
 dA=(1-F(1,1000)*(F(int(K[p]))+F(17,10)))*(1-F(1,1000)*(F(int(K[q]))+F(17,10)))
 dB=1-F(1,1000)*(F(int(K[r]))+F(17,10))
 AA=np.zeros_like(A[f'{l}_1_AA']);BB=np.zeros_like(A[f'{l}_1_OO'])
 AA[:,S['ia']]=[float(dA**j)for j in range(5)];BB[:,0]=[float(dB**j)for j in range(5)]
 E,DE,O,DO,J=[A[f'{l}_1_{k}']for k in ('M1','D1','M2','D2','J')]
 Ke=np.eye(len(E))-solve(E,DE,assume_a='pos');Ko=np.eye(len(O))-solve(O,DO,assume_a='pos')
 DD=np.zeros((4,len(E)));GG=np.zeros((4,len(O)))
 for i in range(2,-1,-1):
  DD[i]=solve(E,J@BB[2-i],assume_a='pos')+Ke@DD[i+1]
  GG[i]=solve(O,J.T@AA[2-i],assume_a='pos')+Ko@GG[i+1]
 x=state(5,.31);xx=x/np.sqrt(v);E,O=feat_sector(xx[None],S);features=[E[0],O[0]]
 for k,(P,D)in enumerate(((AA,DD),(BB,GG))):
  for i in range(3):
   mon=(r,)if k else tuple(sorted((p,q)));d=dB if k else dA
   a={mon:(M(d**i),M(d**i))};aa={mon:(M(d**(i+1)),M(d**(i+1)))};g=poly(D[i],S,bool(k),scale[1-k],C[l])
   for poly0,f0,sc in [(a,P[i],scale[k]),(aa,P[i+1],scale[k]),(g,D[i],scale[1-k]*M(C[l]))]:
    x0=ev(poly0,x);y0=features[k]@f0*float(sc);validation.append(abs(x0-y0))
   rows.append((l,k,i,a,aa,g))
assert max(validation)<1e-12,max(validation)
with open('MH_WEAK_B_FOURSTEP_DAMP_DUAL_POLY.txt','w')as f:
 f.write(str(len(rows))+'\n')
 for l,k,i,*polys in rows:
  f.write(f'{l} {k} {i}\n')
  for P in polys:
   f.write(str(len(P))+'\n')
   for t,(x,m)in P.items():
    f.write(' '.join([str(len(t)),*map(str,t),mp.nstr(x,40),mp.nstr(m,40)])+'\n')
out=dict(scope='exact float-coefficient semantics, original Gaussian named basis normalized with rational v, exact reference damping A/B; J D/F deterministically recomputed from fixed 8351 Galerkin matrices, no refit',nterms=len(rows),max_fixture_error=max(validation),input_sha={p:hashlib.sha256(Path(p).read_bytes()).hexdigest()for p in ['MH_WEAK_B_CHARGED_TRIAL_8351_11.npz']},polynomial_sha=hashlib.sha256(Path('MH_WEAK_B_FOURSTEP_DAMP_DUAL_POLY.txt').read_bytes()).hexdigest())
Path('MH_WEAK_B_FOURSTEP_DAMP_DUAL_EXPORT.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
