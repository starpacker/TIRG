from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import json
from math import isqrt
root=Path(__file__).resolve().parent
# execute first tensor code definitions but not expensive loop
p=root/'first_tensor_resid.py';e={'__file__':str(p)}
exec(p.read_text().split('out=defaultdict(F)\nfor left,right')[0],e)
E=e['e'];Fa=e['Fa'];G=e['G'];lam=e['lam'];Dword=e['Dword'];gamma=e['gamma'];BB=e['BB'];BP=e['Bprime'];phi=e['phi'];dx=e['dx'];orb=E['orb'];norm=E['norm']
def sub(a,b):return (a[0]-b[1],a[1]-b[0])
def sc(a,c):return tuple(sorted((a[0]*c,a[1]*c)))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def phiiv(l,m):return sc(sub(BB(m),BB(l)),1/(l+m))
def dxiv(l,m,k):
 if k!=l:return sc(sub(phiiv(k,m),phiiv(l,m)),1/(k-l))
 return sc(sub(sc(BP(l),-(l+m)),sub(BB(m),BB(l))),1/(l+m)**2)
def sqrtup(x,D=10**24):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
err=defaultdict(F)
for left,right,sg in [(Fa,G,1),(G,Fa,-1)]:
 for w,v in Dword(left).items():
  iv=dxiv(lam(left),lam(right),lam(w));mid=dx(lam(left),lam(right),lam(w))
  r=max(abs(mid-iv[0]),abs(mid-iv[1]))
  for z,c in gamma(w,right).items():err[orb(z)[0]]+=2*abs(v*c)*r
bound=sqrtup(sum(r*r*norm(w)/orb(w)[1]for w,r in err.items()if w))
out={'scope':'actual exact Fréchet N1 polynomial coefficient interval vs chosen rational midpoint','rounding_sd_upper':float(bound),'rounding_sd_exact':str(bound),'constant_error_upper':float(err.get((),0))}
print(json.dumps(out,indent=2))
