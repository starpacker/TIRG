from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
from math import factorial,sqrt
import contextlib,io
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_passive_gram_all/bochner.py'
e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('N=len(pairs);ia=')[0],e)
W=e['W']; WS=e['WS']; neg=e['neg']; sub=e['sub']; s=e['s']; PL=e['PL']; PU=e['PU']; quartic=e['quartic']; canonical=e['canonical']
import sys
m=F(5,2); h=F(1,250); a,b=((1,1,0),(1,1,0)) if "--bb" in sys.argv else ((1,0,0),(1,2,0));c=(2,2,0)
def p3(p):
 z=defaultdict(F)
 for i in W:
  for j in W:
   k=sub(sub(p,i),j)
   if k in WS:z[tuple(sorted((i,j,k)))]+=F(1,6)
 return z
Rf=p3(c); Rf[(c,)]+=1-m
Rg=defaultdict(F);Rg[tuple(sorted((a,b)))]+=2*(1-m)
for i,j in [(a,b),(b,a)]:
 for r,v in p3(i).items():Rg[tuple(sorted(r+(j,)))]+=v
def deriv(poly,k):
 q=defaultdict(F)
 for r,v in poly.items():
  n=r.count(k)
  if n:
   rr=list(r);rr.remove(k);q[tuple(rr)]+=n*v
 return q
def wick(poly):
 q=defaultdict(F)
 for r,v in poly.items():
  q[r]+=v
  if len(r) in (2,3):
   for i,j in combinations(range(len(r)),2):
    if r[i]==neg(r[j]):q[tuple(r[k] for k in range(len(r))if k not in (i,j))]+=v*s(r[i])
 return q
def gn(poly):
 z=defaultdict(F)
 for r,v in wick(poly).items():
  n=F(1)
  for k,i in Counter(r).items():n*=factorial(i)*s(k)**i
  z[len(r)]+=v*v*n
 return z
def norm_grad(p):
 z=defaultdict(F)
 for k in W:
  for n,v in gn(deriv(p,k)).items():z[n]+=v
 return z
nf=norm_grad(Rf);ng=norm_grad(Rg)
# Strict rational enclosures throughout; floats only human-readable display.
from math import isqrt
import json,hashlib
D=F(9665,1000)
def sqrtup(x,L=10**10):
 return F(isqrt(x.numerator*L*L//x.denominator)+1,L)
def sqrtlo(x,L=10**10):
 return F(isqrt(x.numerator*L*L//x.denominator),L)
def fourthup(x):return sqrtup(sqrtup(x))
# Rank-two real centered chaos: E Q^4 <= 15(E Q^2)^2.
# Vector extension via L² triangle on component squares, complex coords as real.
F4=fourthup(D)*(fourthup(F(15))*sqrtup(nf[2])+sqrtup(nf[0]))
# Hilbert-valued Gaussian hypercontractivity on homogeneous degree1,3.
G4=fourthup(D)*(sqrtup(F(27))*sqrtup(ng[3])+sqrtup(F(3))*sqrtup(ng[1]))
G2=sqrtup(D*sum(ng.values()))
Xa4=fourthup(quartic(canonical(tuple(sorted((a,a,neg(a),neg(a))))))[1])
Xb4=fourthup(quartic(canonical(tuple(sorted((b,b,neg(b),neg(b))))))[1])
# Exact true R3 neutral odd A2 form gap ≥21 (see report).
# Actual M L² norm upper recomputed directly from true P power intervals.
def K(k):return 9*sum(x*x for x in k)
def A(k):return K(k)+m
M2=F(0)
for k in W:
 for l in W:
  j=neg(e['add'](k,l))
  if j in WS:
   coeff=F(2*(K(l)-K(k)))/(A(k)+A(l)+A(j))
   M2+=coeff*coeff*PU[j]/2
Mnorm=sqrtup(M2)
N=Mnorm+F('23.603')/sqrtlo(F(21))
# For df/ dg with damping, use ∫₀ᵗ e^(-λu)du ≤ t−λt²/2+λ²t³/6.
lf=A(c);lg=A(a)+A(b)
def avg_time(lam):return h/2-lam*h*h/6+lam*lam*h**3/24
# Cubic group averaging fixed coordinate legs reduces norm by sqrt(2/orbit_size).
fee1=avg_time(lf)*F4*(sqrtup(F(2,12 if a==b else 6))*Xb4+sqrtup(F(2,12 if a==b else 24))*Xa4)
fee2=avg_time(lg)*sqrtup(F(2,12))*G2
fee3=h*h/6*F4*G4
total=N*(fee1+fee2+fee3)
x=h*(lf+lg)/2
atten=1-x+x*x/2-x**3/6 # Jensen + alternating lower bound
sign_abs=F(sys.argv[1]) # independently sealed actual source upper -0.0617390861
margin=atten*sign_abs-total
assert F(0)<x<1
out={'scope':'actual original passive R3 pure weak J finite gap B signed generator-current Duhamel kernel; no physical sampling',
     'gamma_gradient_chaos2_F':{n:float(v) for n,v in nf.items()},
     'gamma_gradient_chaos2_G':{n:float(v) for n,v in ng.items()},
     'actual_Fgrad_L4_upper':float(F4),'actual_Ggrad_L4_upper':float(G4),
     'actual_Ggrad_L2_upper':float(G2),'actual_Xa_L4_upper':float(Xa4),'actual_Xb_L4_upper':float(Xb4),
     'actual_M_norm_upper':float(Mnorm),'actual_N_norm_upper':float(N),'A2_neutral_odd_gap':21,
     'C_averaged_error_bounds':[float(fee1),float(fee2),float(fee3)],
     'normalized_current_error_upper':float(total),'normalized_main_negative_margin_lower':float(atten*sign_abs),
     'normalized_full_negative_margin_lower':float(margin),
     'finite_h_integral_upper':float(-h*margin),
     'exact_positive_margin_guard':margin>0,
     'margin_lower_rational':str(margin),
     'source_dependencies_sha256':{str(z.relative_to(root)):hashlib.sha256(z.read_bytes()).hexdigest() for z in
     [src,root/'fn_history_R3_hodge_score_control/REPORT_ZH.md',root/'fn_field_R3_B_hodge_cross/LEDGER.jsonl']}}
print(json.dumps(out,indent=2))
# New anisotropic residual Hodge energy + exact row-restricted M pairing.
# For fixed row k (or its full spatial orbit), the A2 form lower on its components
# is K_k+K_l+2+odd charge cost >= K_k+3+9|k|_1
# since K_l + 9|k+l|_1 >= 9|k|_1, scalar odd path cost >=1+9|q|_1.
def rowfloor(k):return F(K(k)+3+9*sum(map(abs,k)))
def rowM(k,other=None):
 z=F(0)
 for l in W:
  j=neg(e['add'](k,l))
  if j not in WS:continue
  cc=F(2*(K(l)-K(k)))/(A(k)+A(l)+A(j))
  moment=PU[j] if other is None else quartic(canonical(tuple(sorted((j,neg(j),other,neg(other))))))[1]
  z+=cc*cc*moment
 return sqrtup(z)
# Exact true gradient Rf=L residual from polynomial derivative products (quartic).
def actualgrad2(poly):
 z=F(0)
 for k in W:
  pp=deriv(poly,k)
  for r,v in pp.items():
   for w,u in pp.items():
    roots=tuple(sorted(tuple(neg(p) for p in r)+w))
    if not roots:ll=uu=F(1)
    elif len(roots)==2:ll,uu=PL[roots[0]],PU[roots[0]]
    else:ll,uu=quartic(canonical(roots))
    z+=v*u*(uu if v*u>=0 else ll)
 return sqrtup(z)
F2=actualgrad2(Rf)
def orbit(k):
 from itertools import product,permutations
 return len({tuple(sg[i]*k[ix[i]] for i in range(3)) for sg in product((-1,1),repeat=3) for ix in permutations(range(3))})
# M conserved under cubic spatial symmetries; pairing with each wedge has row M norm
# directly, not total M. Residual pairing uses group projection followed by weighted
# A2 lower diagonal. sqrt(2/n) remains valid because weights invariant.
def res_factor(k):return F('23.603')*sqrtup(F(2,orbit(k))/rowfloor(k))
# time average including other base damping exactly upper via exp <=quadratic;
# integrand on t in [0,h], u in [0,t]: exp(-lg(h-t)-lf*u).
# first moments h/2, h²/6 each; second: pure h³/12 each, cross h³/24.
def avg_damped(lam,other):
 return h/2-(lam+other)*h*h/6+(lam*lam+other*other)*h**3/24+lam*other*h**3/24
fee1b=avg_damped(lf,lg)*(F2*(rowM(a,b)+rowM(b,a))+F4*(res_factor(a)*Xb4+res_factor(b)*Xa4))
fee2b=avg_damped(lg,lf)*G2*(rowM(c)+res_factor(c))
fee3b=N*fee3
totalb=fee1b+fee2b+fee3b
marginb=atten*sign_abs-totalb
outb={'scope':'actual hidden q weak current one-insertion; weighted row fees','true_Fgrad_L2_upper':float(F2),'rowfloors':[int(rowfloor(k))for k in (a,b,c)],'Mrowcaps':[float(rowM(a,b)),float(rowM(b,a)),float(rowM(c))],'fees':[float(x)for x in (fee1b,fee2b,fee3b)],'total':float(totalb),'main':float(atten*sign_abs),'margin':float(marginb),'margin_rational':str(marginb),'strict_negative':marginb>0,'finite_h_integral_upper':float(-h*marginb)}
print(json.dumps(outb,indent=2))
