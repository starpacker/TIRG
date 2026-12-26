"""Exact-rational stationary mass-tangent/finite-burn price at original fixed cutoff."""
from fractions import Fraction as F
from math import factorial as fac,comb
from itertools import product
import json
from pathlib import Path
U=10**30
def ceil(x):return -(-x.numerator//x.denominator)
def root(x,n):
 if not x:return F()
 a=ceil(x*U**n);lo=0;hi=1
 while hi**n<a:hi*=2
 while hi-lo>1:
  m=(hi+lo)//2
  if m**n>=a:hi=m
  else:lo=m
 return F(hi,U)
def exp_upper(x,N=100):
 s=sum(x**k/F(fac(k))for k in range(N+1))
 first=x**(N+1)/fac(N+1)
 assert x<N+2
 return s+first/(1-x/F(N+2))
elow=sum(F(1,fac(k))for k in range(35))
K=[9*sum(i*i for i in z) for z in product(range(-3,4),repeat=3)if sum(i*i for i in z)<=9]
assert len(K)==123
def moment(K,q,b,pmax=12):
 v=[1/(q+k)for k in K];a=1/q
 cumul=[F()]+[2**(j-1)*fac(j-1)*sum(x**j for x in v)+fac(j)*b*b*(2*a)**(j-1)for j in range(1,pmax+1)]
 m=[F(1)]
 for j in range(1,pmax+1):m.append(sum(comb(j-1,k-1)*cumul[k]*m[j-k]for k in range(1,j+1)))
 return m
ga=moment(K,F('2.974'),F('.824'));init=moment(K,F('2.974'),F());passm=moment(K,F(1),F())
sigma=F('.4251917227372341')
pass_cap=exp_upper(sum(F(1,1+k)for k in K)**2/8)
def mp(p,arm):
 return root((1+sigma*sigma)*ga[p] if arm=='active'else pass_cap*passm[p],2*p)
def gp(p):return root(init[p],2*p)
# D²B as a bilinear map: N||X|| + 2|g|sqrt[(ΣK)Kmax].
C=F(1,25)*root(F(sum(K)*max(K)),2)
def bounds(p,S,arm):
 M=mp(p,arm);M3=mp(3*p,arm);D=M+gp(p);D3=M3+gp(3*p)
 c=C if arm=='active'else F()
 a=1/elow**S
 H3=M3+D3/elow
 k=D+(123*(M3+D3/2)+c)*D3*H3
 dx=D*a;dz=(M+S*k)*a
 Y=M+dx;H=M+D*S*a
 return dx,dz,Y,H
def witness(d,S,arm):
 dx,dz,Y,H=bounds(d,S,arm)
 # coefficient sum=1, two reversal monomials, four adjacent edges average.
 return 2*d*(dz*Y**(d-1)+(d-1)*H*dx*Y**(d-2))
# Original B weights use |h w / I|. Rigorous crude bound I(h)/h ≥ e^{-81h}; hence sum ≤ Σ |w| exp(81h).
bcoef=F('1.23')*exp_upper(F('0.324')) # .115+.195+.92 =1.23
noisemax=F('.000747661916065065') # outward from original camera calibration
rows=[]
for S in [6,12,18,24,30,32,34,36,38,40,45]:
 # A average of +,- then subtract passive. A resonance and B odd derivative only.
 Ares=witness(4,S,'active')+witness(4,S,'passive')
 # power current noise expectation adds two quadratic monomials, ≤ noisemax sum coefficients.
 # p=2 uses same moment proof; each of two coefficients multiplies a reversal power difference.
 A_pair=Ares+2*noisemax*(witness(2,S,'active')+witness(2,S,'passive'))
 B=bcoef*witness(3,S,'active')
 rows.append(dict(S=S,A_resonance=float(Ares),A_pair_noise_correct=float(A_pair),B_weighted=float(B),active_mass_tangent_L4_error=float(bounds(4,S,'active')[1])))
out=dict(scope='strict continuous finite-burn bias upper for original fixed-box stationary witness mass derivative; no timestep or sampling error price; polynomial witnesses only, not KL',K_count=len(K),active_moments={str(p):float(mp(p,'active'))for p in (2,3,4,6,9,12)},passive_moments={str(p):float(mp(p,'passive'))for p in (2,3,4,6,9,12)},C_active=float(C),passive_density_cap=float(pass_cap),B_weight_coefficient_upper=float(bcoef),rows=rows)
# supplemental outward decimal displays
for row in rows:
 S=row['S'];row['outward_A_resonance']=str(F(ceil((witness(4,S,'active')+witness(4,S,'passive'))*U),U))
print(json.dumps(out,indent=2));Path('burn_bound.json').write_text(json.dumps(out,indent=2)+'\n')
