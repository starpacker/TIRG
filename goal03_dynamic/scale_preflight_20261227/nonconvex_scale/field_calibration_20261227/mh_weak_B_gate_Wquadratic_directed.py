"""Bound W quadratic nonlinear mean shift times signed B1 linear-reference P.
Directed interval calculation of source Fourier moments; uses audited guarded
P fifth-chaos input and existing absolute-mass guarded low coefficients.
No simulator or data. Exact h=1/1000, Gaussian nu_{K+1.8}.
"""
import json,itertools,math,hashlib
from collections import defaultdict,Counter
from fractions import Fraction as F
from pathlib import Path
from mpmath import iv
from mh_weak_B_short_time_selection import C as Cexact
from mh_weak_B_gate_hermite_line import triidx
from mh_augmented_direction_covariance import W,K
iv.dps=50;N=123;h=F(1,1000);s=[1/(F(int(k))+F(9,5))for k in K];su=sum(s);var=s+[2*h]*(2*N)
def I(x):
 q=F(x);return iv.mpf(q.numerator)/iv.mpf(q.denominator)
def upper(x):
 # Exact rational upward rounding onto decimal 1e-20 grid via interval comparison.
 d=10**20;k=int(float(x.b)*d)+1
 while not bool(I(F(k,d)).a>=x.b):k+=1
 return F(k,d)
def disp(x):return float(upper(x))
def filehash(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
inputs=['MH_QUINTIC_B1_PLOW.txt','MH_WEAK_B_GATE_QUINTIC_B1_ALLSRC.json']
# Each low coefficient c supplied as prior guard input, absolute-mass error
# <=1e-6 mass (prior long double/double audited), multiply final sum by
# 1+1e-6. Recalculate with directed rational arithmetic; no floating norm.
# The input is explicitly conditional on the upstream coefficient audit.
lo=defaultdict(lambda:I(0));lines=Path(inputs[0]).read_text().splitlines();assert int(lines[0])==len(lines)-1
for line in lines[1:]:
 d,*v=line.split();d=int(d);t=tuple(map(int,v[:d]));c,ab=map(F,v[-2:]);assert d in (1,3) and tuple(sorted(t))==t and ab>=abs(c)
 assert all(0<=i<N or 2*N<=i<3*N for i in t)
 norm=math.prod(var[i]for i in t)*math.prod(math.factorial(m)for m in Counter(t).values())
 lo[d]+=I((abs(c)+F(1,10**6)*ab)**2*norm*(1+F(1,10**6)))
hi=json.loads(Path(inputs[1]).read_text(),parse_float=F)
lo[5]=sum((I(r['guarded_display']*(1+F(1,10**6)))for r in hi['rows']if r['common']+r['other']==5),I(0))
# Gaussian chaos product formula: ||I_d(f) I_e(g) resultant degree d+e-2r||2
# <= r! C(d,r)C(e,r)*sqrt((d+e-2r)!/(d!e!)) ||I_d||2 ||I_e||2.
def fourth(degrees):
 sums=defaultdict(lambda:I(0))
 for d,v in degrees.items():
  for e,w in degrees.items():
   for r in range(min(d,e)+1):
    j=d+e-2*r
    c=I(math.factorial(r)*math.comb(d,r)*math.comb(e,r))*iv.sqrt(I(F(math.factorial(j),math.factorial(d)*math.factorial(e))))
    sums[j]+=c*iv.sqrt(v*w)
 return iv.sqrt(iv.sqrt(sum((v*v for v in sums.values()),I(0))))
# Complex 3-chaos bounds use Q * conjugate(Q) in same product formula,
# contraction norm Cauchy Schwarz valid in complexified real Hilbert space.
c3=fourth({3:I(1)})
def Pnorm(p):
 assert p>=4
 return fourth({i:I((p-1)/3)**i*v for i,v in lo.items()})
# Exact Fourier mode e1=-h/2 Σs x_k, e3=-h/6 :x^3:_k.
# Grid alias absent because support |axis|<=3, triple <=9, modulo13 cannot
# fold ±10..16 onto retained [-3,3]. Covariance E|e3,k|²=6(h/6)² convolution.
modes=[tuple(map(int,v))for v in W];idx={k:i for i,k in enumerate(modes)}
kk=sorted(set(int(i)for i in triidx.reshape(-1)))
s3={}
for k in kk:
 v=modes[k];z=F(0)
 for i,p in enumerate(modes):
  for j,q in enumerate(modes):
   r=tuple(v[t]-p[t]-q[t]for t in range(3));l=idx.get(r)
   if l is not None:z+=s[i]*s[j]*s[l]
 s3[k]=z
# E|x_k|^p = (p/2)! s_k^(p/2) for nonzero Fourier modes;
# all triad modes nonzero. p is even for x/e1.
def xnorm(k,p):
 assert modes[k]!=(0,0,0)and p%2==0
 return iv.sqrt(I(s[k]))*I(math.factorial(p//2))**I(F(1,p))
def enorm(k,p,kind):
 if kind==1:return I(h*su/2)*xnorm(k,p)
 assert p>=4
 q=iv.sqrt(I(h*h*s3[k]/6))
 return c3*(I(F(p-1,3))**I(F(3,2)))*q
dr=[1-h*(F(k)+F(17,10))for k in (9,18,45)]
C=[Cexact[l]*sum((dr[(l+1)%3]*dr[(l+2)%3])**j*dr[l]**(3-j)for j in range(4))/4 for l in range(3)]
# fixed algebraic Holder exponents; not fit to any physical data.
choices={(1,1):(10,12,14),(1,3):(24,24,5),(3,1):(24,5,24),(3,3):(28,7,7)}
parts={}
for (a,b),(px,pe,pf)in choices.items():
 pp=1/(F(1,2)-F(1,px)-F(1,pe)-F(1,pf));assert pp>=4
 wt=I(0)
 for l in range(3):
  p=(l+1)%3;q=(l+2)%3
  for t in triidx:
   wt+=I(abs(C[l])/len(triidx))*xnorm(int(t[l]),px)*enorm(int(t[p]),pe,a)*enorm(int(t[q]),pf,b)
 v=wt*Pnorm(pp);parts[f'{a}{b}']=dict(exponents=[px,pe,pf,str(pp)],L2_upper=disp(v),upper_fraction=str(upper(v)))
tot=sum(F(v['upper_fraction'])for v in parts.values())
out=dict(scope='actual W quadratic shift only times signed B1 linear-reference P, conditioned on audited P coefficients; Gaussian L2 bound; not actual full gate',P_degree_variance_upper={str(i):disp(v)for i,v in lo.items()},complex_chaos3_L4_factor=disp(c3),parts=parts,L2_upper=float(tot),L2_upper_fraction=str(tot),input_sha256={p:filehash(p)for p in inputs},h=str(h))
Path('MH_WEAK_B_GATE_WQUADRATIC_DIRECTED.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
