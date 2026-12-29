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
