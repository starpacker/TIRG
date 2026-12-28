"""Independent direct rational 8-field Wick pairing fixture."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import json
s={i:F(1,3+abs(i))for i in range(-3,4)}
@lru_cache(None)
def w(t):
 if not t:return F(1)
 a=t[0];return sum(s[a]*w(t[1:j]+t[j+1:])for j in range(1,len(t))if t[j]==-a)
out=[]
for k in (1,2,3):
 Z=[(p,k-p)for p in s if k-p in s];C=[(p,-k-p)for p in s if -k-p in s]
 ex=sum(w(tuple(sorted(a+b+c+d)))for a,b,c,d in product(Z,C,Z,C));v=2*sum(sp*s.get(k-p,0)for p,sp in s.items())
 alt=sum(sp**2*s.get(p+k,0)**2 for p,sp in s.items());block=sum(sp*s.get(p+k,0)**2*s.get(p+2*k,0)for p,sp in s.items())
 formula=2*v*v+16*(alt+2*block);assert ex==formula
 out.append(dict(k=k,direct=str(ex),cycle=str(formula),matched=True))
Path('COLE_HOPF_ENERGY_CYCLE_FIXTURE.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
