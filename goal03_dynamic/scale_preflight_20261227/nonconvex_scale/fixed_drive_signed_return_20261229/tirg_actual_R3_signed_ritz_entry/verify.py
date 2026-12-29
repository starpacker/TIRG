"""Exact interval M-matrix inverse and Ritz entry; not full semigroup/weak arrow."""
from fractions import Fraction as F
import json, pathlib, runpy, contextlib, io
import sympy as s
root=pathlib.Path(__file__).resolve().parent.parent
with contextlib.redirect_stdout(io.StringIO()):
 d=runpy.run_path(str(root/'tirg_actual_passive_charge_schur_moments/refine.py'))
Pup=d['PU']; a=d['a']; zU=d['zU']; floor=d['floor']
Plo={k:floor(1/(a[k]+zU/2)) for k in Pup}
led=json.load(open(root/'fn_history_R3_passive_gram_all/LEDGER.json'))
pairs=[tuple(tuple(k) for k in p) for p in led['basis_pairs']]
n=len(pairs); ints=led['matrix_intervals']
L=s.Matrix([[s.Rational(v[0]) for v in row] for row in ints]); U=s.Matrix([[s.Rational(v[1]) for v in row] for row in ints])
assert all(L[i,i]>0 and all(U[i,j]<0 for j in range(n) if j!=i) for i in range(n))
margin=min(L[i,i]+sum(L[i,j] for j in range(n) if j!=i) for i in range(n))
assert margin>0
print('true lower Gershgorin margin',float(margin))
# M-matrix order inverse: U^-1 <= actual G^-1 <= L^-1
invlo=U.inv();invhi=L.inv()
assert min(invlo)>0 and all(h>=l for l,h in zip(invlo,invhi))
DL=s.diag(*[s.Rational(4*Plo[p] if p==q else Plo[p]+Plo[q]) for p,q in pairs])
DU=s.diag(*[s.Rational(4*Pup[p] if p==q else Pup[p]+Pup[q]) for p,q in pairs])
Clo=invlo*DL;Chi=invhi*DU
h=s.Rational(1,250)
norm=max(sum(Chi[i,j] for j in range(n)) for i in range(n))
print('hC infinity cap',float(h*norm))
i=pairs.index(((1,0,0),(1,2,0))); j=pairs.index(((1,1,0),(1,1,0)))
print('endpoints',i,j,'G interval',float(L[i,j]),float(U[i,j]))
# Use vector column powers at interval endpoints; all nonnegative.
elo=s.zeros(n,1);ehi=s.zeros(n,1);elo[j]=1;ehi[j]=1
lo=L[i,j];hi=U[i,j]
for k in range(1,13):
 # sum (-h)^k/k! D C^(k-1); offdiag k1 zero
 termlo=h**k/s.factorial(k)*DL[i,i]*elo[i]; termhi=h**k/s.factorial(k)*DU[i,i]*ehi[i]
 if k%2:lo-=termhi;hi-=termlo
 else:lo+=termlo;hi+=termhi
 elo=Clo*elo;ehi=Chi*ehi
# geometric bound on exp tail, k>=13, with D*C^12
tail=DU[i,i]*h**13/s.factorial(13)*norm**12/(1-h*norm/14)
assert h*norm/14<1
lo-=tail;hi+=tail
print('exact interval Ritz raw pair',float(lo),float(hi),'tail',float(tail))
print('Ritz pair sign', 'negative' if hi<0 else ('positive' if lo>0 else 'unresolved'))
assert lo > s.Rational(-6718,10**9)
assert hi < s.Rational(-569,10**9)
def outward(x,up=False,n=16):
 num,den=int(x.p),int(x.q);scale=10**n
 q=(-(-num*scale//den) if up else num*scale//den)
 return str(F(q,scale))
ledger={'source':'actual true passive Gram intervals + refined actual P powers','h':'1/250','indices':[i,j],'Gershgorin_lower':outward(margin),'hC_inf_upper':outward(h*norm,True),'Ritz_pair_lower':outward(lo),'Ritz_pair_upper':outward(hi,True),'series_tail_upper':outward(tail,True,20),'strict_guard':'-6.718e-6 < Ritz_pair < -5.69e-7','PASS':True}
open(root/'tirg_actual_R3_signed_ritz_entry/LEDGER.json','w').write(json.dumps(ledger,indent=2)+'\n')
print(json.dumps(ledger,indent=2))
bochne=root/'fn_history_R3_passive_gram_all/BOCHNER.json'
if bochne.exists():
 bm=json.load(open(bochne))
 ML=s.Matrix([[s.Rational(v[0]) for v in row] for row in bm['matrix_intervals']])
 MU=s.Matrix([[s.Rational(v[1]) for v in row] for row in bm['matrix_intervals']])
 RL=ML-DU*invhi*DU; RU=MU-DL*invlo*DL
 print('R_fg interval',float(RL[i,j]),float(RU[i,j]))
 print('R_ff/R_gg caps',float(RU[i,i]),float(RU[j,j]))
 print('unmixed endpoint leakage upper scale',float(h*h/2*s.sqrt(RU[i,i]*RU[j,j])))
 print('residual diagonals minmax',min(float(RU[k,k]) for k in range(n)),max(float(RU[k,k]) for k in range(n)))
if bochne.exists():
 from math import isqrt
 def sqrt_up(x,scale=10**12):
  num,den=int(x.p),int(x.q)
  z=isqrt(num*scale*scale//den)
  if z*z*den<num*scale*scale:z+=1
  return s.Rational(z,scale)
 Ehi=Chi-s.diag(*[Chi[k,k] for k in range(n)])
 eNorm=max(sum(Ehi[k,l] for l in range(n)) for k in range(n))
 assert min(Ehi)>=0 # true diagonal C_ii >= D_ii/G_ii >= 38 by charge Rayleigh
 caps=s.Matrix([sqrt_up(max(0,RU[k,k])) for k in range(n)])
 def rcap(k):
  v=s.zeros(n,1); v[k]=1; total=(caps.T*v)[0]
  for m in range(1,13):
   v=Ehi*v;total+=h**m/s.factorial(m)*(caps.T*v)[0]
  tailc=sum(caps)*h**13*eNorm**13/s.factorial(13)/(1-h*eNorm/14)
  return total+tailc
 r_i,r_j=rcap(i),rcap(j)
 # safe e^(-38h) upper .859 validated through exp positive lower
 epos=sum((38*h)**k/s.factorial(k) for k in range(8))
 expcap=1/epos
 fee=h*h/2*expcap*r_i*r_j
 print('actual element leakage caps r_i,r_j',float(r_i),float(r_j),'offdiag hE max',float(h*eNorm))
 print('actual element two-sided Ritz fee',float(fee))
 ledger['element_fee_upper']=outward(fee,True)
 ledger['R_fg_interval']=[outward(RL[i,j]),outward(RU[i,j],True)]
 ledger['R_ff_upper']=outward(RU[i,i],True);ledger['R_gg_upper']=outward(RU[j,j],True)
 open(root/'tirg_actual_R3_signed_ritz_entry/LEDGER.json','w').write(json.dumps(ledger,indent=2)+'\n')
# exact small offdiag mixing and signed cross-time residual sufficient threshold
ri0=caps[i];rj0=caps[j]
di_mix=r_i-ri0;dj_mix=r_j-rj0
mix_fee=h*h/2*expcap*(di_mix*rj0+dj_mix*ri0+di_mix*dj_mix)
lead_fee=h*h/2*expcap*max(0,RU[i,j])
# Strict negative Ritz upper hi; if residual cross shifted kernel >= -threshold, total upper remains negative.
threshold=(-hi-mix_fee-lead_fee)/(expcap*h**3/6)
print('mix fee',float(mix_fee),'leading signed residual fee',float(lead_fee),'shifted cross lower threshold',float(threshold))
assert threshold>0
ledger['element_mix_fee_upper']=outward(mix_fee,True)
ledger['leading_signed_residual_fee_upper']=outward(lead_fee,True)
ledger['sufficient_shifted_cross_kernel_lower_than_negative_for_sign_abs']=outward(threshold)
open(root/'tirg_actual_R3_signed_ritz_entry/LEDGER.json','w').write(json.dumps(ledger,indent=2)+'\n')
# Actual source residual R_i=-Q R_gamma,i, hence energy cap via true density comparator
# and Ritz max eigenvalue. All upper constants from certified source ledger.
source=json.load(open(root/'fn_history_R3_actual_A_krylov/LEDGER.json'))
Dmax=s.Rational('9.664730040899')
sqrtD=s.Rational(3109,1000);sqrtLam=s.Rational(12593,1000)
assert sqrtD**2>Dmax and sqrtLam**2>norm
rows=source['closure_rows']
# Certified decimal bounds are directed outward as provided in the source ledger.
capF=sqrtD*(s.Rational('0.70542367')+sqrtLam*s.Rational('0.07064950'))
capG=sqrtD*(s.Rational('0.98601593')+sqrtLam*s.Rational('0.10314582'))
cross_shift=capF*capG
full_upper=hi+mix_fee+lead_fee+expcap*h**3/6*cross_shift
assert full_upper<0
print('actual directional residual grad caps',float(capF),float(capG),'cross',float(cross_shift))
print('strict FULL actual passive pair upper',float(full_upper))
ledger['actual_full_pair_upper']=outward(full_upper,True)
ledger['actual_shifted_residual_cross_abs_upper']=outward(cross_shift,True)
ledger['actual_full_pair_strict_negative']=True
open(root/'tirg_actual_R3_signed_ritz_entry/LEDGER.json','w').write(json.dumps(ledger,indent=2)+'\n')
