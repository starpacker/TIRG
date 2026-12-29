"""Actual R3 passive raw closure full semigroup signed residual upper.
Uses true Gram/M and exact Gaussian polynomial source bounds; no physical data."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,isqrt
import json,runpy,contextlib,io,hashlib
import sympy as sy
root=Path(__file__).resolve().parent.parent
with contextlib.redirect_stdout(io.StringIO()):
 rr=runpy.run_path(str(root/'tirg_actual_passive_charge_schur_moments/refine.py'))
 gg=runpy.run_path(str(root/'fn_history_R3_actual_A_krylov/verify.py'))
Lsrc=root/'fn_history_R3_passive_gram_all/LEDGER.json'
Msrc=root/'fn_history_R3_passive_gram_all/BOCHNER.json'
rsrc=root/'tirg_actual_R3_signed_ritz_entry/LEDGER.json'
ld=json.loads(Lsrc.read_text());md=json.loads(Msrc.read_text());rd=json.loads(rsrc.read_text())
pairs=[tuple(tuple(k)for k in p)for p in ld['basis_pairs']];N=len(pairs)
L=sy.Matrix([[sy.Rational(v[0]) for v in row]for row in ld['matrix_intervals']])
U=sy.Matrix([[sy.Rational(v[1]) for v in row]for row in ld['matrix_intervals']])
ML=sy.Matrix([[sy.Rational(v[0])for v in row]for row in md['matrix_intervals']])
MU=sy.Matrix([[sy.Rational(v[1])for v in row]for row in md['matrix_intervals']])
assert min(L[i,i]+sum(L[i,j]for j in range(N)if i!=j)for i in range(N))>0
IL=U.inv();IU=L.inv();assert min(IL)>0 and all(x<=y for x,y in zip(IL,IU))
a=rr['a'];PL={p:rr['floor'](1/(a[p]+rr['zU']/2))for p in rr['ks']};PU=rr['PU']
DL=sy.diag(*[sy.Rational(4*PL[p] if p==q else PL[p]+PL[q])for p,q in pairs])
DU=sy.diag(*[sy.Rational(4*PU[p] if p==q else PU[p]+PU[q])for p,q in pairs])
BU=IU*DU
lamcap=max(sum(BU[i,j]for j in range(N))for i in range(N))
# A_L generalized eigenvalues positive, bounded by infinity norm.
def Fsym(x):return F(int(x.p),int(x.q))
def sqrtup(x,n=10**10):return F(isqrt(x.numerator*n*n//x.denominator)+1,n)
def rrational(x,up=False,n=18):
 D=10**n;y=Fsym(x) if not isinstance(x,F) else x
 z=(-(-y.numerator*D//y.denominator) if up else y.numerator*D//y.denominator)
 return str(F(z,D))
density=gg['density'];assert pairs==gg['pairs']
r2=[v*g for v,g in zip(gg['Rnorms'],gg['GramG'])]
r=[sqrtup(density*x)for x in r2]
i=pairs.index(((1,0,0),(1,2,0)));j=pairs.index(((1,1,0),(1,1,0)))
gradgamma=[gg['residual'](*pairs[k])[1]for k in [i,j]]
grads=[sqrtup(density)*sqrtup(v)+sqrtup(Fsym(lamcap))*r[k]for k,v in zip([i,j],gradgamma)]
tau=grads[0]*grads[1]
RU=MU-DL*IL*DL
Rcross=max(F(0),Fsym(RU[i,j]))
h=F(1,250);hf=sy.Rational(h)
# Offdiagonal B=D0+E, E>=0. Comparison with Metzler amplitude shows
# |exp(-tB)-exp(-tD0)| <= exp(tE)-I (componentwise).
E=BU.copy()
for k in range(N):E[k,k]=0
norm1=max(sum(E[k,l]for k in range(N))for l in range(N));assert norm1>=0
rv=sy.Matrix([sy.Rational(x)for x in r])
def ell(k):
 v=sy.zeros(N,1);v[k]=1;s=sy.S(0)
 for n in range(1,9):
  v=E*v
  s+=hf**n/sy.factorial(n)*(rv.T*v)[0]
 # tail n>=9, vector norm1 and positive power
 z=hf*norm1;assert z/10<1
 tail=max(rv)*z**9/sy.factorial(9)/(1-z/10)
 return Fsym((s+tail)/hf)
li,lj=ell(i),ell(j)
leading=h*h/2*Rcross
timed=h**3/6*tau
leakage=h**3/6*(li*r[j]+lj*r[i])+h**4/24*li*lj
error=leading+timed+leakage
Ritzupper=F(rd['Ritz_pair_upper'])
upper=Ritzupper+error
assert upper<F(-1,10**7)
# Optional independently proved actual even charge-2b spectral floor38.
# Diagonal B_ii=D_i (G^-1)_ii >= D_i/G_ii >=38 by actual Rayleigh.
# Thus all time segments (including off-diagonal Dyson leakage) carry e^-38h.
fac=F(859,1000)
x=38*h
assert sum((-x)**n/F(factorial(n)) for n in range(7))<fac
shifted_upper=Ritzupper+fac*error
assert shifted_upper<F(-17,10**8)
out={'scope':'actual original raw passive semigroup closure pair full P_h, not weak arrow','spectral_Ritz_upper':float(lamcap),'residual_endpoint_norm_caps':[float(r[i]),float(r[j])],'residual_gradient_caps':[float(x)for x in grads],'tau':float(tau),'R_fg_upper':float(Rcross),'h_offdiag_B_norm1_upper':float(hf*norm1),'evolution_lipschitz_caps':[float(li),float(lj)],'leading_fee':float(leading),'cross_time_fee':float(timed),'evolution_fee':float(leakage),'total_fee':float(error),'actual_Ritz_upper':float(Ritzupper),'actual_full_pair_upper':float(upper),'exact_upper_fraction':rrational(upper,True),'strict_negative':upper<0,'dependencies':{str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest()for p in [Lsrc,Msrc,rsrc,root/'fn_history_R3_actual_A_krylov/verify.py',root/'tirg_actual_passive_charge_schur_moments/refine.py']}}
out['optional_charge_floor38']={'exp_upper':str(fac),'actual_full_pair_upper':float(shifted_upper),'exact_upper_fraction':rrational(shifted_upper,True),'strict_guard':'full raw passive covariance < -1.7e-7','dependency': 'tirg_actual_passive_charge_parity_gap (root exact true passive gap)'}
print(json.dumps(out,indent=2))
