from pathlib import Path
p=Path(__file__).resolve().parent.parent/'tirg_actual_B_R3_direct_source_certificate'/'certify.py'
exec(p.read_text().split('terms=[]')[0])
from itertools import product
z2={(1,1,1):F(1)}
# reference f*Z=Z² Q^-3/2 w(ξ,η), phase moment cos² sin^{2j}.
base=[]
for (i,j),c in alpha.items():
 base.append((F(3,2)+i+3*j,j,{m:v*c/F(2*j+2) for m,v in mul(z2,mul(powp(X,i),powp(I,j))).items()}))
def laguerre(mode,n):
 p={}
 for k in range(n+1):
  m=tuple(k if i==mode else 0 for i in range(3))
  p[m]=F((-1)**k*comb(n+1,n-k),factorial(k))*l[mode]**k
 return p
def halfgamma(m):
 return scale(sqrtpi,F(factorial(2*m),2*4**m*factorial(m)))
def overlap(n):
 poly={(0,0,0):one}
 for i,k in enumerate(n):poly=mul(poly,laguerre(i,k))
 out=(zero,zero)
 for den,j,p in base:
  for m,c in mul(p,poly).items():
   # radial order sum(m)-den = 1.5 + polynomial monomial degree
   torder=F(sum(m))-den
   assert torder.denominator==2
   rr=halfgamma(int(torder+F(5,2)))
   out=add(out,times(angular({m:c},den,j),rr))
 return out
z_norm=F(1,2)/(l[0]*l[1]*l[2])
from itertools import product
modes=[a for a in product(range(-3,4),repeat=3) if sum(v*v for v in a)<=9]
vis=[(0,1,0),(1,1,0),(1,2,0)]
H=set(modes)-set(vis)-{tuple(-x for x in i) for i in vis}
S={a:1/(9*sum(v*v for v in a)+F('2.974')) for a in H}
vs=[]
for i in vis:
 v=zero
 for a in H:
  for b in H:
   r=tuple(i[k]-a[k]-b[k] for k in range(3))
   if r in H:v+=S[a]*S[b]*S[r]/6
 vs.append(v)
# Replay companion exact rational q-norm certificate, no rounded bounds.
import runpy
partner=Path(__file__).resolve().parent.parent/'fn_field_actual_sum_leg'/'hidden_gamma_third_floor.py'
exact=runpy.run_path(str(partner))
qlo=[x[0] for x in exact['qnorm']]
qhi=[x[1] for x in exact['qnorm']]
assert vs==exact['vs']
total_lo=sum(v*a for v,a in zip(vs,qlo));total_hi=sum(v*a for v,a in zip(vs,qhi))
captlo=zero;capthi=zero
minabs=lambda a:0 if a[0]<=0<=a[1] else min(abs(v) for v in a)
result=[]
for degree in range(5):
 for n in product(range(degree+1),repeat=3):
  if sum(n)!=degree:continue
  ov=overlap(n)
  norm=z_norm*(n[0]+1)*(n[1]+1)*(n[2]+1)
  energy_lo=minabs(ov)**2/norm;energy_hi=max(abs(v) for v in ov)**2/norm
  fac=sum(v*li*(1+2*k) for v,li,k in zip(vs,l,n))
  captlo+=fac*energy_lo;capthi+=fac*energy_hi
 result.append({"degree":3+2*degree,"captured":[float(captlo),float(capthi)],"K3_residual":[float(total_lo-capthi),float(total_hi-captlo)]})
 print(result[-1],flush=True)
assert total_lo-capthi>0
assert F(".00128")<total_lo-capthi and total_hi-captlo<F(".00130")
import json
(Path(__file__).resolve().parent/"LAGUERRE_PROJECTION.json").write_text(json.dumps(result,indent=2)+"\n")
