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
