"""Exact rational Fourier-Wick contractions and interval passive curl price.
No physical path sampling; zero mode and third leg real conjugate pair."""
from itertools import product
from collections import Counter,defaultdict
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
import math,json
iv.dps=50;R=iv.mpf
w=[v for v in product(range(-3,4),repeat=3)if sum(i*i for i in v)<=9]
K={v:9*sum(i*i for i in v)for v in w};idx={v:i for i,v in enumerate(w)};kk=(2,1,0);zero=(0,0,0);N=len(w)
opp={idx[v]:idx[tuple(-i for i in v)]for v in w}
add=lambda a,b:tuple(i+j for i,j in zip(a,b))
sub=lambda a,b:tuple(i-j for i,j in zip(a,b))
c={i:F(5,5*K[v]+8)for i,v in enumerate(w)} # precision K+1.6
g=F(1,50)
def rat(q):return R(q.numerator)/q.denominator
def upper(x):
 s=10**24;f=F(int((x*s).b)+1,s);assert rat(f)>x;return f
def wick_norm(d):
 return sum(v*v*math.prod(c[i] for i in ids)*math.prod(math.factorial(n)for n in Counter(ids).values())for ids,v in d.items())
# polynomial CG: C_i=2g(K_k-K_l)x_(k-l), C G where G=Qx+Πx³/6
trips=defaultdict(Counter)
for i,j in product(range(N),repeat=2):
 s=add(w[i],w[j])
 for v in w:
  y=add(s,v)
  if y in K:trips[y][tuple(sorted((i,j,idx[v])))]+=1
raw4=Counter();raw2=Counter()
for l in w:
 m=sub(kk,l)
 if m not in K:continue
 coeff=2*g*(K[kk]-K[l])
 raw2[tuple(sorted((idx[l],idx[m])))]+=coeff*(K[l]+1)
 for ijk,mul in trips[l].items():
  raw4[tuple(sorted((*ijk,idx[m])))]+=coeff*F(mul,6)
wick2=raw2.copy()
for ix,coef in raw4.items():
 for a in range(4):
  for b in range(a):
   if ix[a]==opp[ix[b]]:
    key=tuple(ix[j]for j in range(4)if j not in (a,b))
    wick2[key]+=coef*c[ix[a]]
# two real orthonormal coords = 2 complex modulus norm
v4=2*wick_norm(raw4);v2=2*wick_norm(wick2)
# center charged nonzero k, double contractions vanish.
assert v4>0 and v2>0
print('raw quartic terms',len(raw4),'Wick quadratic',len(wick2),'Gaussian q=K+1.6 L2 squares',float(v4),float(v2))
# passive reference Gaussian density pi/gamma1.6 <= exp(.54)/Z via radial envelope
mratio=iv.exp(R('.54'))/R('.62632568')
CG4=mratio**R('.25')*(9*iv.sqrt(rat(v4))+R(15)**R('.25')*iv.sqrt(rat(v2)))
# for all linear projections, pi dominated in convex expectation by bare gamma K+1.
traceC=F(0);traceD=F(0);DG4sq=R(0);trQ=sum(1+v for v in K.values())
R2=R('4.26') # archived R norm
for k in (kk,tuple(-i for i in kk)):
 for l in w:
  m=sub(k,l)
  if m not in K:continue
  cc=2*g*(K[k]-K[l]);dd=g*(K[l]+K[m]-K[k])
  traceC+=cc**2/F(1+K[m]);traceD+=dd**2/F(1+K[m])
  DG4sq+=rat(dd**2)*3*(1+K[m]+R2)
C4=3**R('.25')*iv.sqrt(rat(traceC))
DG4=iv.sqrt(DG4sq)
# quadratic source P3 f(xi) HS variance under standard real Gaussian.
# use Wick contraction nonzero momentum: Gaussian chaos degree 2, L4 <=3 L2.
fv=F(0);maxcoef=F(0)
for k in (kk,tuple(-i for i in kk)):
 for l in w:
  m=sub(k,l)
  if m not in K:continue
  coef=g*F(K[l]+K[m]-K[k],2)
  fv+=2*coef**2;maxcoef=max(maxcoef,abs(coef))
fnoise4=R(15)**R('.25')*iv.sqrt(rat(fv))
# full grad L8 by Gibbs vector recursion ||G||_(2p)^2 <= ||trH+(2p-2)||H||||_p
def norm_R(p):
 r=R('1.8')+iv.sqrt(R('3.24')+12*p)
 return r*(iv.exp(R('.3')*r-r*r/24)/R('.62632568'))**(R(1)/p)
# ||T||_p same R bound by quartic; H operator <=82+sqrt45*T/2.
p=4
G8sq=R(trQ)+(R(N)/2)*norm_R(p)+(2*p-2)*(82+iv.sqrt(R(45))*norm_R(p)/2)
fG4=iv.sqrt(R(2))*rat(maxcoef)*G8sq
h=R('.001');nu=R('.000224')
# psi(d)=C_x d - P3 f(d), any accepted proposal d=-hG+sqrt(2h)xi, reject d=0.
# center psi(-hG). Noise part exactly sqrt(2h)(C_x+h Df_G)xi-2h f(xi).
accepted=iv.sqrt(2*h)*R(3)**R('.25')*(C4+h*DG4)+2*h*fnoise4
# rejection contribution bounded by shift magnitude with no reward for rejection.
refused=h*CG4+h*h*fG4
psi_dev=(accepted**4+refused**4)**R('.25')
# Both accepted: difference of Gaussian linear and centered quadratic chaos,
# both L4 bounds increase by sqrt(2). One accepted: independent flag of
# opposite candidate, at worst probability 1, pays N+shift. Both reject: zero.
grad4=((iv.sqrt(2)*accepted)**4+2*(accepted+refused)**4)**R('.25')/2
grad4=min(grad4.b,psi_dev.b)

# shift evaluation from actual x to midpoint in its third coordinates only.
# quadratic correction: original Hessian g K Delta0 times third midpoint displacement.
from mh_local_curvature_tail import norm_c,norm_R as old_R,norm_f
def pairdev(p):
 chi=R(2**(p//2)*math.factorial(p//2))**(R(1)/p)
 drift=iv.exp(R('.55')/p)*(iv.sqrt(2*p*(46+old_R(p)))+iv.sqrt(2)*norm_f(p))
 return iv.sqrt(2*h)*chi+h*drift
def zero(p):return norm_c(p)/(nu*R('.02')*45)
# H step path L2 comparison, then bound exact correction with H moments at p=4.
b_phys2=iv.exp(R('.55')/2)*grad4+R('.9')*zero(4)*pairdev(4)
b_white2=iv.sqrt(nu)*b_phys2
# transfer only bounded function b_white^2 clipped at threshold, path TV once for total.
cap2=R('.0001')
total2=3*b_white2**2+3*cap2*R('.000000006421563')
out={'scope':'upper on clipped summed squared interior affine direction tilt coefficients (white), fixed original path conditional on inherited TV, not KL; reference conditional curvature required separately','curl_HS_pi_2_sq':float(rat(traceC).b),'CG_gaussian_Wick_v2':float(rat(v2).b),'CG_gaussian_Wick_v4':float(rat(v4).b),'CG_pi_4_upper':float(CG4.b),'DG4_upper':float(DG4.b),'proposal_centered_accepted_L4_upper':float(accepted.b),'rejected_branch_shift_L4_upper':float(refused.b),'passive_gradient_4_upper':float(grad4.b),'cap_affine_white_2_upper':float(b_white2.b),'clip_squared_each':float(cap2.b),'three_true_clipped_sum_squared_upper':float(upper(total2))}
print(json.dumps(out,indent=2));(Path(__file__).parent/'MH_CURL_WICK_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
