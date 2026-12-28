"""Sample-free outward lower/upper of original quartic Gibbs normalization,
using exact Gaussian Wick moments and bounded-exponent inequality.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from mpmath import iv
from pathlib import Path
from math import nextafter,inf
import json
iv.dps=45
I=iv.mpf
S=[p for p in product(range(-3,4),repeat=3)if sum(z*z for z in p)<=9];K={p:9*sum(z*z for z in p)for p in S}
def fi(v):return I(v.numerator)/v.denominator
def bounds(x):return [nextafter(float(x.a),-inf),nextafter(float(x.b),inf)]
def calc(c,target=F(17,10)):
 q={p:1/(K[p]+c)for p in S};m=sum(q.values());b=(c-1)/2-m/4;d=(c-1)*m/2-m*m/8
 sp=defaultdict(F);t=defaultdict(F)
 for p in S:
  for r in S:
   k=tuple(x-y for x,y in zip(p,r));sp[k]+=q[p]*q[r];t[k]+=q[p]**2*q[r]
 h2=sum(v*v for v in q.values());h3=sum(v**3 for v in q.values());C=sum(t[p]*sp[p]for p in sp)
 y2=2*b*b*h2+sum(s*s for s in sp.values())/24
 y3=8*b**3*h3-3*b*b*h2*h2+b*C-sum(s**3 for s in sp.values())/8
 det=I(1)
 for p in S:det*=fi((K[p]+target)/(K[p]+c))
 pre=iv.sqrt(det)*iv.exp(fi(d))
 L=F(3,2)*(c-1)**2-d
 assert L>0
 # exp(y)<=1+y+k y² for all y<=L; ratio integral ∫_0¹ (1-t)e^{ty}dt monotone.
 kap=(iv.exp(fi(L))-1-fi(L))/fi(L)**2
 low=pre*fi(1+y2/2+y3/6)
 high=pre*(1+kap*fi(y2))
 return dict(reference=float(c),target=float(target),lower=bounds(low)[0],upper=bounds(high)[1],mu2=float(y2),mu3=float(y3),L=float(L),ratio=float((high/low).b))
def main():
 # Predeclared rational grid; each bound is simultaneous deterministic.
 rows=[calc(F(c,20)) for c in range(36,81)]
 lo=max(rows,key=lambda x:x['lower']);hi=min(rows,key=lambda x:x['upper'])
 old=calc(F(28,10),F(2));assert old['lower']>1.2929168
 result=dict(scope='rigorous directed interval for true original Gibbs normalizer at Gaussian precision Q+.7, no static samples',best_lower=lo,best_upper=hi,combined=[lo['lower'],hi['upper']],ratio=hi['upper']/lo['lower'],old_lower_replay=old,rows=rows)
 (Path(__file__).parent/'MH_WEAK_B_QUARTIC_PARTITION.json').write_text(json.dumps(result,indent=2)+'\n')
 print(result['combined'],result['ratio'], 'refs',lo['reference'],hi['reference'])
if __name__=='__main__':main()
