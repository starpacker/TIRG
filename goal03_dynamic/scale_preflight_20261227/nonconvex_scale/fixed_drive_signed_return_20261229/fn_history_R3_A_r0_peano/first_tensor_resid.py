from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
import json,hashlib
root=Path(__file__).resolve().parent
src=root/'first_source.py'
e={'__file__':str(src)}
exec(src.read_text().split('base=defaultdict(F)')[0],e)
Fa,G=e['Fa'],e['G'];lam=e['lam'];Dword=e['Dword'];BB=e['BB'];Bprime=e['Bprime'];midpoint=e['midpoint'];wigprod=e['wigprod'];neg=e['neg'];av=e['av'];sqn=e['sqn']
def phi(l,m):return (midpoint(BB(m))-midpoint(BB(l)))/(l+m)
def dx(l,m,k):
 if k!=l:return (phi(k,m)-phi(l,m))/(k-l)
 return (-midpoint(Bprime(l))*(l+m)-(midpoint(BB(m))-midpoint(BB(l))))/(l+m)**2
def gamma(w,z):
 out=defaultdict(F)
 for i,p in enumerate(w):
  for j,q in enumerate(z):
   if p!=neg(q):continue
   for rr,v in wigprod(w[:i]+w[i+1:],z[:j]+z[j+1:]):out[rr]+=v
 return out
out=defaultdict(F)
for left,right,sg in [(Fa,G,1),(G,Fa,-1)]:
 for w,v in Dword(left).items():
  fac=2*sg*v*dx(lam(left),lam(right),lam(w))
  for rr,cc in gamma(w,right).items():out[rr]+=fac*cc
out=av(out)
sd2=sqn(out)
res={'scope':'analytic first Fréchet coefficient of actual charge-tensor trial residual N, higher-order interaction remainder unpaid','orbit_counts':dict(Counter(map(len,out))),'gamma_sd_N_first':float(sd2)**.5,'gamma_mean_N_first':float(out.get((),0)),'rank_sd':{k:float(sqn({r:v for r,v in out.items()if len(r)==k}))**.5 for k in sorted(set(map(len,out)))},'exact_var':str(sd2),'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest()}
print(json.dumps(res,indent=2))
# Fold the first tensor residual into v_c=A_gamma^-1 N1; exact next residual D v_c.
Dc=defaultdict(F)
for w,v in out.items():
 if not w:continue
 for z,t in Dword(w).items():Dc[z]+=v*t/lam(w)
Dc=av(Dc)
z2=sqn(Dc)
print(json.dumps({'scope':'exact mathematical polynomial D A_gamma^-1 N1, no actual higher-order semigroup bound','orbit_counts':dict(Counter(map(len,Dc))),'gamma_sd_D_v1':float(z2)**.5,'gamma_mean_D_v1':float(Dc.get((),0)),'exact_var':str(z2)},indent=2))
Path(__file__).with_name('TENSOR_N1_ROWS.json').write_text(json.dumps([{'word':w,'coef':str(v),'v_c':str(v/lam(w))if w else '0'}for w,v in sorted(out.items())if v],separators=(',',':'))+'\n')
