"""Two bounded reversal-odd characteristic witnesses on same five-frame A movie.
Only analytic collaborator Gaussian benchmark; no interacting data, no simulation.
"""
from pathlib import Path
import sys,json,math,hashlib
from fractions import Fraction as Fr
from collections import defaultdict
from itertools import product
import mpmath as mp
import sympy as sy
P=Path(__file__).resolve().parent;SRC=P.parent/'fn_history_theta_source/TIRG_Phase03_theta'
sys.path.insert(0,str(SRC/'mixing'));sys.path.insert(0,str(SRC/'src'))
from audit import compute
from radial import evaluate
iv=mp.iv;iv.dps=60;mp.mp.dps=75;I=iv.mpf
Q=iv.pi**2/16;h=I('0.25');sigma2=I('0.01');lam=I('0.75')
rates=[1+n*Q for n in (1,2,5)]
n=5;dim=30
def up(z):return math.nextafter(float(z.b),math.inf)
def lo(z):return math.nextafter(float(z.a),-math.inf)
def enc(z):return [lo(z),up(z)]
def idx(k,t,part):return 2*(5*k+t)+part
def canonical(k):
 k=tuple(k)
 return tuple(-x for x in k)if next((x for x in k if x),1)<0 else k
def reverse(k):
 z=[0]*dim
 for m in range(3):
  for t in range(5):
   for p in range(2):z[idx(m,4-t,p)]=k[idx(m,t,p)]
 return canonical(z)
def raw_map(factors):
 # exact real-product expansion and polarization by all 16 Rademacher signs
 out=defaultdict(Fr)
 for im in product((0,1),repeat=4):
  if sum(im)%2:continue
  weight=(-1)**(sum(im)//2+sum(x*c for x,(_,_,c) in zip(im,factors)))
  for eps in product((-1,1),repeat=4):
   k=[0]*dim
   for (m,t,_),p,e in zip(factors,im,eps):k[idx(m,t,p)]+=e
   out[canonical(k)]+=Fr(weight*math.prod(eps),16)
 return {k:w for k,w in out.items()if w}
def odd_map(factors):
 out=defaultdict(Fr)
 for k,c in raw_map(factors).items():out[k]+=c;out[reverse(k)]-=c
 return {k:w for k,w in out.items()if w}
def var(k):
 # complex variance1, real and imaginary variance1/2; same frozen detector noise
 ans=I(0)
 for m in range(3):
  for p in range(2):
   for t in range(5):
    a=k[idx(m,t,p)]
    if not a:continue
    for s in range(5):
     b=k[idx(m,s,p)]
     if b:ans+=a*b*(iv.exp(-rates[m]*h*abs(t-s))+(sigma2 if t==s else 0))/2
 return ans*lam**2
def ir(w):return I(w.numerator)/w.denominator
# source-only exact bounds; use interval UPPER normalization rounded outward
# to 12 decimal places (stored rational) rather than a fitted empirical bound.
def normalize(mp0):
 W={k:c*iv.exp(var(k)/2)for k,c in mp0.items() if not (c.a==0 and c.b==0)}
 B=sum(max(abs(c.a),abs(c.b))for c in W.values())
 b=Fr(math.ceil(up(B)*10**12),10**12)
 assert ir(b).a>=B.b
 # exact definition is interval-parametrized transcendental coefficients;
 # deployable approximation frozen as decimal rounding and paid deterministic error
 out=[];err=I(0)
 for k,c in sorted(W.items()):
  v=c/ir(b);mid=(float(v.a)+float(v.b))/2
  dec=Fr(round(mid*10**16),10**16);di=ir(dec);er=max(abs(v.a-di.b),abs(v.b-di.a))
  err+=er
  out.append(dict(k_integer=list(k),coefficient_rational=str(dec),exact_coefficient_interval=enc(v)))
 return b,out,up(err)
def real_fixture(factors):
 # exact symbolic identity of polarization: sum ε products of (k·y)^4 / 4!
 xs=sy.symbols('x:'+str(dim),real=True);z=0
 # direct polynomial expansion only sparse support of at most 8 variables
 for k,w in raw_map(factors).items():
  z+=sy.Rational(w.numerator,w.denominator)*sum(k[i]*xs[i]for i in range(dim)if k[i])**4/sy.factorial(4)
 target=sy.re(sy.prod(xs[idx(m,t,0)]+sy.I*(-1 if c else 1)*xs[idx(m,t,1)]for m,t,c in factors))
 return sy.expand(z-target)==0
# Cross U_t V_0 orientation in mixing.md, and h-filtered 2h.
def cross(t):return [(0,t,0),(2,t,0),(1,0,1),(1,0,1)]
def radial(m,t):return [(m,0,0),(m,0,0),(m,0,1),(m,t,1)]
A,B,C=rates;filterc=iv.exp(-(A+C)*h)+iv.exp(-2*B*h)
cmap=defaultdict(lambda:I(0))
for k,w in odd_map(cross(2)).items():cmap[k]+=ir(w)
for k,w in odd_map(cross(1)).items():cmap[k]-=filterc*ir(w)
cb,cterms,cerr=normalize(cmap)
vals,errors,H=compute(iv,Q,h)
assert all(0 in z for z in errors)
# a=-J in mixing convention. Standardized complex coordinates multiply by sqrt(w_a w_b) w_c.
crossscale=iv.sqrt(A*C)*B
cv=-vals['alpha']*crossscale*lam**4/ir(cb)
cw=vals['beta']*crossscale*lam**4/ir(cb)
cm=-vals['gamma']*crossscale*lam**4/ir(cb)
cc=-vals['delta']*crossscale*lam**4/ir(cb)
cands=[];tests={}
for m in range(3):
 for t in range(1,5):
  factors=radial(m,t);rmap={k:ir(w)for k,w in odd_map(factors).items()}
  rb,rterms,rerr=normalize(rmap)
  L=evaluate(iv,Q,h*t)[2+3*m]
  scale=rates[m]**2
  rv=-2*L*scale*lam**4/ir(rb)
  rw=I(8)/3*L*scale*lam**4/ir(rb)
  rm=L*scale*lam**4/ir(rb)
  det=rv*cw-cv*rw
  # Gaussian source-only selection: max guaranteed |det| lower among radial candidates.
  score=0 if 0 in det else min(abs(lo(det)),abs(up(det)))
  cands.append(dict(mode=m,lag=t,v=enc(rv),w=enc(rw),M=enc(rm),det=enc(det),score=score,B=str(rb),n=len(rterms),implementation_error=rerr))
  tests[m,t]=(rv,rw,rm,rb,rterms,rerr,det)
best=max(cands,key=lambda x:x['score']);m,t=best['mode'],best['lag'];rv,rw,rm,rb,rterms,rerr,det=tests[m,t]
assert 0 not in det
# Frozen isolate test with exact rational approximation to cross and radial w weights.
# Sign choose v_iso positive; identity is c_w*r_v-r_w*c_v=det.
aw=Fr(round(((float(cw.a)+float(cw.b))/2)*10**16),10**16)
bw=Fr(round(((float(rw.a)+float(rw.b))/2)*10**16),10**16)
norm=abs(aw)+abs(bw);sign=-1 if det.b<0 else 1
weights=[sign*aw/norm,-sign*bw/norm]
V=ir(weights[0])*rv+ir(weights[1])*cv
W=ir(weights[0])*rw+ir(weights[1])*cw
M=ir(weights[0])*rm+ir(weights[1])*cm
C0=ir(weights[1])*cc
impl=up(ir(abs(weights[0]))*I(rerr)+ir(abs(weights[1]))*I(cerr))
assert V.a>0
# bound numerical implementation |Psi|<=1 by exact max abs sum upper rescale if needed.
# Exact witness uses declared fixed rational normalization plus exact Gaussian exponential coefficients.
# For practical rounded coefficient version, if necessary divide by 1+impl.
out=dict(scope='analytic Gaussian matching only; Jp vs genuine J eigenline J² at a=-J,p=M=c=0; local time-homogeneous second-order insertions canceled as source proof; no interacting measurement or exponent',
source_zip_sha256=hashlib.sha256((SRC.parent/'TIRG_Phase03_theta.zip').read_bytes()).hexdigest(),source_formula_sha256={str(q.relative_to(SRC)):hashlib.sha256(q.read_bytes()).hexdigest() for q in [SRC/'mixing/audit.py',SRC/'src/radial.py',SRC/'math/radial.md',SRC/'mixing/mixing.md',SRC/'pair/proof.md']},Q=enc(Q),dimensionless_h='1/4',noise_complex_variance='1/100',frequency='3/4',coordinate_order='index=2*(5*mode+frame)+quad; modes (1,0),(1,1),(1,2); real/imag standardized sqrt(w)*X; each frame 0,h,2h,3h,4h',
selection='all 12 analytic radial shell/lag candidates, maximize guaranteed lower |det| with fixed cross filter W(2h)-cW(h); no interacting roots read',
cross=dict(v=enc(cv),w=enc(cw),JM=enc(cm),Jc=enc(cc),B=str(cb),filter=enc(filterc),terms=cterms,implementation_error=cerr,formula='Re U_late V_early; 2h-h OU filtered'),
radial=dict(v=enc(rv),w=enc(rw),JM=enc(rm),Jc=[0,0],B=str(rb),mode=m,lag=t,terms=rterms,implementation_error=rerr),
all_radial_candidates=cands,determinant=enc(det),isolate=dict(weights=list(map(str,weights)),Jp=enc(V),J2_residual=enc(W),JM=enc(M),Jc=enc(C0),implementation_expectation_error=impl,normalization='exact rational weights sum abs=1; rounded exp-coeff test divide by 1+implementation_expectation_error if strict sup norm necessary'),
symbolic_polarization_checks=[real_fixture(radial(m,t)),real_fixture(cross(1)),real_fixture(cross(2))])
assert all(out['symbolic_polarization_checks'])
(P/'FROZEN_TWO_TESTS.json').write_text(json.dumps(out,indent=2)+'\n')
print('chosen',best);print('cross',out['cross']['v'],out['cross']['w'],out['cross']['B'],len(cterms),'det',out['determinant']);print('isolate',out['isolate'])
print('polarization exact',out['symbolic_polarization_checks'])
