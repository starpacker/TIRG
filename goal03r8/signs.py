"""All single-curl four-leg sources on the A camera, exact rational signs."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'goal03r7'))
from pairing import radial,V,K,F
from itertools import combinations_with_replacement,product,permutations
def orbit(v):
 return min(tuple(sorted(tuple(s*x[j] for j,s in zip(p,h)) for x in v))
            for p in permutations(range(3)) for h in product((-1,1),repeat=3))
def size(x):return sum(a*a for a in x)
def channels():
 legs=[tuple(s*x for x in k) for k in ((1,0,0),(1,1,0),(1,2,0)) for s in (-1,1)]
 count={}
 for (i,j),(k,l) in product(combinations_with_replacement(legs,2),repeat=2):
  if size(i)==size(j):continue
  z=tuple(a+b for a,b in zip(i,j))
  if size(z)>9 or any(a+b+c for a,b,c in zip(z,k,l)):continue
  tri=orbit((z,k,l))
  count[tri]=count.get(tri,0)+1
 return count
def check():
 assert -radial([72],3)<F('.0206')*12*72*(1-F('.00015')*72)
 assert -radial([36],3)<F('.055')*6*36*(1-F('.00015')*36)
 assert -radial([18],3)<F('.078')*12*18*(1-F('.00015')*18)
 assert -radial([9,45],3)<F('33.7')*(1-F('.00015')*45)
 U={9:F('21.4')/54,18:F('.078'),36:F('.055'),45:F('.027'),72:F('.0206')}
 M={k:1+k+F('3.65')+V/(4*K.count(k)) for k in U}
 out={}
 for tri,n in channels().items():
  s=tuple(sorted(map(size,tri)))
  k=[9*r for r in s]
  d=[F('.02')*(sum(k)-2*i) for i in k]
  c=[x-F('.45') for x in d]
  upper=sum(x*(M[i] if x>0 else 1/U[i]) for i,x in zip(k,c))
  direct=sum(x*(1/U[i] if x>0 else M[i]) for i,x in zip(k,d))
  if s in [(1,5,8),(1,2,5)]:
   a,b=54*d[0],k[1]*K.count(k[1])*d[1]
   N,D=(1490,F('33.7')) if s==(1,5,8) else (403,F('21.4'))
   assert 0<N-a-b and (N-a-b)**2<4*a*b
   direct=max(direct,N/D+d[2]*M[k[2]])
  print(s,'count',n,'bare lower',float(direct),'centered upper',float(upper))
  assert upper<0
  assert s not in out
  out[s]=direct>0
 assert len(out)==5 and [s for s,v in out.items() if not v]==[(2,2,8)]
if __name__=='__main__':check()
