"""Block by momentum transferred through form internal slot + contracted Wick legs."""
import sys,json,math
from fractions import Fraction as F
from pathlib import Path
from math import comb,factorial as fac
here=Path(__file__).resolve().parent
sys.path[:0]=['/tmp/tirg-active/goal03_dynamic/density_hodge_second','/tmp/tirg-restore-addons/goal03_dynamic/density_hodge_product']
from euclid_full_residual import four,mass,ur,fmt
raw=json.load(open(here.parent/'visible_stein_third/G_bins.json'))
G=[[{tuple(p):F(v)for p,v,n in row}for row in a]for a in raw]
z5=json.load(open(here/'shifted_rank5.json'));z6=json.load(open(here/'shifted_rank6.json'))
T=[ [[]for _ in range(d+1)]for d in range(6)];T[4]=z5;T[5]=z6
S=[[{tuple(k):F(m,n*comb(d,j)*(1<<104))for k,m,n in row}for j,row in enumerate(a)]for d,a in enumerate(T)]
# B[p] represents one oriented momentum p (not whole orbit), so restore multiplicity.
N={tuple(p):n for a in raw for row in a for p,v,n in row}
N.update({tuple(k):n for a in T for row in a for k,m,n in row})
z=[F()for _ in range(10)]; receipts=[]
for d in (4,5):
 for e in range(5):
  for a in range(min(d,e)+1):
   k=d+e-2*a
   A=S[d][a];B=G[e][e-a]
   m=sum(u*B.get(p,0)*N[p]for p,u in A.items())
   plain=sum(u*N[p]for p,u in A.items())*sum(u*N[p]for p,u in B.items())
   fac0=comb(d,a)*comb(e,a)*fac(a)
   r=fac0*ur(fac(k)*m)
   z[k]+=r
   receipts.append(dict(d=d,e=e,a=a,k=k,block_mass=fmt(m,30),ordinary_mass=fmt(plain,30),L2=fmt(r,24)))
# Gamma L4 by vector-valued Minkowski/hypercontractive per chaos.
g2=sum(v*v for v in z);g4norm=sum(ur(F(3)**k)*v for k,v in enumerate(z))
# alternate more conservative fourth bound from prior action tensor can still be used.
g4=min(g4norm**4,F(json.load(open(here/'mixed_score_price.json'))['gamma4'])+F(1,10**24))
sig=F('.4251917227372341');mu2=g2+sig*ur(g4-g2*g2)if g2*g2*(1+sig*sig)<=g4 else ur((1+sig*sig)*g4)
prior=json.load(open(here/'partial_score_price.json'))
out=dict(scope='shifted-momentum block Frobenius action; Gaussian second moment upper exact integer bins plus outward arithmetic, physical transfer retains conservative fourth moment',terms=receipts,rankL2=[fmt(v,24)for v in z],gamma2=fmt(g2,24),gamma4_hyper=fmt(g4norm**4,24),gamma4_used=fmt(g4,24),muL2=fmt(ur(mu2)),radius=fmt((ur(mu2)+F(prior['Rlow_plus_P']['muL2']))/2),old_e_upper=prior['old_e_upper'])
(here/'shifted_price.json').write_text(json.dumps(out,indent=2)+'\n')
print({k:v for k,v in out.items()if k!='terms'},flush=True)
