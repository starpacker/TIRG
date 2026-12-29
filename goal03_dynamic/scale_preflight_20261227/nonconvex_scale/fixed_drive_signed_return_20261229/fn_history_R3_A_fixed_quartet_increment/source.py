"""Exact local current-source upper preflight for original actual R3 quartet sum.
No physical samples. Distinguish local coefficient from nonzero-lag transport."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import product,combinations
from math import factorial,isqrt
import json,contextlib,io,hashlib
root=Path(__file__).resolve().parent.parent
src=root/'fn_field_R3_B_fixed_drive_bridge/check_triple.py';e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('ks=[(1,0,0)')[0],e)
W=e['W'];WS=e['WS'];s=e['s'];q=e['q'];K=e['K'];Dpoly=e['Dpoly'];diff=e['diff'];norm=e['norm'];sigma=e['sigma'];sub=e['sub'];neg=e['neg'];g=e['g'];sqrtup=e['sqrtup'];fourthup=e['fourthup'];L2mu=e['L2mu'];h=e['h']
ks=[(1,0,0),(1,2,0),(-1,-1,0),(-1,-1,0)]
mom=json.loads((root/'tirg_original_ca938c0/goal03_dynamic/density_history_filter/moments.json').read_text())['1']
D4=[sqrtup(F(mom[k]['norm4_squared'])) for k in ['a','c','d','d']]
def nthup(x,n,d=10**8):
 l=0;u=d+1
 while F(u,d)**n<x:u*=2
 while u-l>1:
  m=(l+u)//2
  if F(m,d)**n<x:l=m
  else:u=m
 return F(u,d)
# actual 2m-th moment of zero mean circular Gaussian comparator X_i using actual density radius
def Xp(k,p):
 assert p%2==0
 m=p//2
 mean=F(factorial(m))*s(k)**m
 var=F(factorial(2*m))*s(k)**(2*m)-mean**2
 return nthup(mean+sigma*sqrtup(var),p)
def Dp(k,p):
 # true density Cauchy and Gaussian chaos hypercontractive L2p
 n=norm(Dpoly(k))
 return nthup(1+sigma*sigma,2*p)*sum(sqrtup(F((2*p-1)**i))*sqrtup(v)for i,v in n.items())
D8=[Dp(k,8)for k in ks]
X4=[Xp(k,4)for k in ks];X8=[Xp(k,8)for k in ks]
# Full physical irreversible current energy <= g² E beta² from orthogonality to gradients.
# Since original b=-grad U+g beta, v=Pi_sol g beta. Beta Wick poly centered at zero mode,
# constant beta_0 is pure gradient and can be removed exactly.
# subtract Gaussian gradient part too? use pure physical beta as safe upper.
B2=F(0)
for p in W:
 poly=defaultdict(F)
 for k in W:
  l=sub(p,k)
  if l in WS:poly[tuple(sorted((k,l)))]+=-9*sum(x*y for x,y in zip(k,l))
 n=norm(poly)
 # centered rank2 (mean beta_0 discarded by constant gradient); E_mu ||beta||² via gamma mean + sigma *std.
 v=n.get(2,F(0))
 B2+=(1+sigma*sqrtup(F(14)))*v
# Improved admissible full gradient trial: Gaussian Hodge pure J solenoidal Wγ
# on centered Y with precision 2.974. Since physical beta=−V_J−V_lambda
# and the shift introduces only linear gradients, same residual norm pays physical g beta.
H2=F(0)
for p in W:
 poly=defaultdict(F)
 for k in W:
  l=sub(p,k)
  if l not in WS:continue
  # δγ M with M_{k,-p}=2(K_-p−K_k)/(q(k)+q(p)+q(l))
  poly[tuple(sorted((k,l)))]+=q(k)*F(2*(K(p)-K(k)),1)/(q(k)+q(p)+q(l))
 H2+=norm(poly).get(2,F(0))
# Hilbert-valued rank2 fourth cap: E||W||4 <=15 (E||W||2)^2; variance<=14 H2².
vnorm=min(g*sqrtup(B2),g*sqrtup((1+sigma*sqrtup(F(14)))*H2))
# Actual full norm by same cubic orbit symmetry, no visible conditional norm used.
def orbit(k):
 from itertools import permutations
 return len({tuple(t[i]*k[ix[i]]for i in range(3))for t in product((-1,1),repeat=3)for ix in permutations(range(3))})
vrow=[vnorm/sqrtup(F(orbit(k))) for k in ks] # replace denominator by directed lower next
def sqrtlo(x,d=10**10):return F(isqrt(x.numerator*d*d//x.denominator),d)
vrow=[vnorm/sqrtlo(F(orbit(k))) for k in ks]
# Subtract arbitrary common gradient of quartet: exact sum of v_i prod others=0.
# Evaluate baseline using protected STATIC Jc and Ja intervals, Jb=-(Ja+Jc)/2.
coef=[]
for i in range(4):
 coef.append(2*sum(q(ks[j])*q(ks[k])for j,k in combinations([t for t in range(4)if t!=i],2)))
Ja=(F('-.000005267903'),F('.000001727373')); Jc=(F('.00000310216630'),F('.00001055972094'))
base=[(coef[0]-coef[2])*a+(coef[1]-coef[2])*c for a in Ja for c in Jc]
baseabs=max(map(abs,base))
# Nonlinear D pieces: E|X_l D_j X_k|² bounded by D4²*(X_l8 X_k8)²;
# E|X_l D_j D_k|² bounded by X4²*D_j8²*D_k8².  Directional derivative D_j wrt -k via true L4 Gaussian.
# Use exact circular Gaussian pair moments when available.
def Xpair4(p,r):
 if p in (r,neg(r)):
  return Xp(p,8)**2
 mean=4*s(p)**2*s(r)**2;second=576*s(p)**4*s(r)**4
 return fourthup(mean+sigma*sqrtup(second-mean*mean))
def expneg_up(r,N=120):
 t=z=F(1)
 for i in range(1,N+1):t*=r/i;z+=t
 return 1/z
def tailX4(k,L):
 # Eγ |X|^(2m)1_|X|>L = s^m m! e^-t Σ_{r<=m}t^r/r!
 t=L*L/s(k);ep=expneg_up(t)
 def M(m):
  return s(k)**m*factorial(m)*ep*sum(t**i/factorial(i) for i in range(m+1))
 return fourthup(M(2)+sigma*sqrtup(M(4)))
def twoD(l,j,k):
 return min(L*D4[j]*D4[k]+tailX4(ks[l],L)*D8[j]*D8[k] for L in [F(i,4)for i in range(2,17)])
errors=[]
for i in range(4):
 err=F(0)
 for l in range(4):
  if l==i:continue
  j,k=[t for t in range(4)if t not in (i,l)]
  err+=2*(q(ks[j])*D4[k]*Xpair4(ks[l],ks[j])+q(ks[k])*D4[j]*Xpair4(ks[l],ks[k])+twoD(l,j,k))
  # derivatives D_j: degree<=2, true L4 via L8 gamma.
  def grad4(a,b):
   n=norm(diff(Dpoly(ks[a]),neg(ks[b])))
   return nthup(1+sigma*sigma,8)*sum(sqrtup(F(7**z))*sqrtup(v)for z,v in n.items())
  err+=4*X4[l]*(grad4(j,k)+grad4(k,j))
 errors.append(err)
bound=baseabs+sum(v*r for v,r in zip(vrow,errors))
threshold=6*F('9.1726983420694e-6')/(h*h)
out={'scope':'actual original R3 fixed-drive local third derivative S3; no nonzero-lag error bound','linear_coefficients':list(map(float,coef)),'static_linear_part_interval':list(map(float,[min(base),max(base)])),'actual_total_current_norm_upper':float(vnorm),'Gaussian_Hodge_residual_norm2':float(H2),'actual_row_current_caps':list(map(float,vrow)),'old_D4':list(map(float,D4)),'D8_caps_generic':list(map(float,D8)),'residual_test_caps':list(map(float,errors)),'local_S3_upper':float(bound),'local_S3_upper_exact':str(bound),'required_uniform_M3':float(threshold),'success_local_proxy_only':bound<threshold,'source_SHA256':{str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest()for p in [src,root/'tirg_original_ca938c0/goal03_dynamic/density_history_filter/moments.json']}}
print(json.dumps(out,indent=2))
