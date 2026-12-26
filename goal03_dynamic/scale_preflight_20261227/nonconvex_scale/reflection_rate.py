"""Independent exact degree-four Bernstein replay and quantitative nonconvex reflected distance."""
from fractions import Fraction as F
from collections import Counter
from math import factorial
from pathlib import Path
import json
here=Path(__file__).resolve().parent
j=json.load(open(here/'bernstein_dual_affine_4_80.json'));D=j['denominator'];n=j['degree'];C=j['Ctheta2']
truth=Counter();got=Counter();piv=0
for b in j['blocks']:
 a=[r.copy()for r in b['matrix']];k0=len(a);d=1
 for x,(i,l)in enumerate(b['indices']):
  for y,(k,m)in enumerate(b['indices']):
   exp=[0]*(4*n+2);exp[-i+n]+=1;exp[k+n]+=1;exp[2*n+1-l+n]+=1;exp[2*n+1+m+n]+=1
   key=tuple(exp);truth[key]+=D*(C-i*k);got[key]+=a[x][y]
 for x in range(k0):
    p=a[x][x];assert p>0;piv+=1
    for y in range(x+1,k0):
        for z in range(x+1,k0):
            u=a[y][z]*p-a[y][x]*a[x][z];assert u%d==0;a[y][z]=u//d
    d=p
assert truth==got
g2=F(1,2500)/F(4,3);u=F(4,3);alpha=2*g2*27*C/u
assert alpha<1
c=u/24
def expup(x,N=150):
 s=sum(x**k/F(factorial(k))for k in range(N+1));first=x**(N+1)/factorial(N+1)
 assert x<N+2
 return s+first/(1-x/F(N+2))
rows=[]
for a in [F(1,2),F(5,4),F(7,4),F(5,2),F(4),F(6)]:
 phi0=1/expup(a*a/(16*c))
 best=None
 for i in range(1,401):
    R=F(i,20)
    if c*R*R<=a:continue
    # ∫_0^R Φ/φ <= R²/(2 phi0); g>=1/2 if lambda<=4 phi0/R².
    lam=min(4*phi0/(R*R),phi0*(c*R*R-a)/2)
    if best is None or lam>best[0]:best=(lam,R)
 lam,R=best
 rows.append(dict(rprime=-float(a),phi_floor=float(phi0),switch_R=float(R),lambda_lower=float(lam),lambda_exact=str(lam),W1_prefactor_upper=float(2/phi0)))
out=dict(scope='exact finite-257-mode physical difference drift bound and reflected distance Wasserstein contraction for rprime<0, no camera KL/critical scaling',degree=n,bernstein_C=C,positive_pivots=piv,identities=len(truth),K_margin_exact=str(1-alpha),quartic_difference_exact=str(c),rows=rows)
(here/'reflection_rate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
