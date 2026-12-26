"""Independent exact Fourier monomial replay; minimize integer diagonal repair."""
import json
from pathlib import Path
from fractions import Fraction as F
from math import comb
from collections import Counter
here=Path(__file__).resolve().parent
j=json.load(open(here/'bernstein_fourier_4_88.json'));D=j['denominator'];n=j['degree'];C=j['Ctheta2'];old=j['repair']
orig=[]
for b in j['blocks']:
 a=[r.copy()for r in b['matrix']]
 for i in range(len(a)):a[i][i]-=old
 orig.append(a)
def chk(r):
 for a in orig:
    M=[t.copy()for t in a];k=len(M);d=1
    for i in range(k):M[i][i]+=r
    for i in range(k):
       piv=M[i][i]
       if piv<=0:return False
       for l in range(i+1,k):
          for m in range(i+1,k):
             x=M[l][m]*piv-M[l][i]*M[i][m];assert x%d==0;M[l][m]=x//d
       d=piv
 return True
lo=-1;hi=old;assert chk(hi)
while hi-lo>1:
 mid=(hi+lo)//2
 if chk(mid):hi=mid
 else:lo=mid
rep=hi
# independently monomial grouping using exponent signatures; exact integers.
truth=Counter();got=Counter()
for b,a in zip(j['blocks'],orig):
 for x,(i,l)in enumerate(b['indices']):
  for y,(k,m)in enumerate(b['indices']):
   exp=[0]*(4*n+2);exp[-i+n]+=1;exp[k+n]+=1;exp[2*n+1-l+n]+=1;exp[2*n+1+m+n]+=1
   key=tuple(exp);truth[key]+=D*(C-i*k);got[key]+=a[x][y]
assert truth==got
Ceff=F(C)+F(rep,D)*comb(4*n,2*n)**2
# scaled kappa4/3: alpha=2g'^2*27*Ceff/u'
g2=F(1,2500)/F(4,3);u=F(4,3);alpha=2*g2*27*Ceff/u
# choose r=-1.25, Kmax=144; bound L=-r+max(0,alpha-1)Kmax from completing square.
L=F(5,4)+max(F(0),alpha-1)*144
out=dict(scope='rigorous weighted Bernstein upper via exact repaired rotation blocks & Mahler absorption, not global contraction',C_raw=C,denominator=D,old_repair=old,min_repair=rep,C_effective=str(Ceff),effective_approx=float(Ceff),positive_pivots=sum(len(a)for a in orig),independent_identities=len(got),alpha=str(alpha),one_sided_L_r_minus1p25=float(L),one_sided_exact=str(L))
(here/'bernstein_fourier_verified.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
