from fractions import Fraction as Q
from itertools import product
# Exact discrete probability audit, including saturated posterior signs.
cnt=0
for weights in product(range(5),repeat=4):
 Z=sum(weights)
 if not Z:continue
 p=list(map(lambda v:Q(v,Z),weights)); sig=(1,1,-1,-1);eps=(1,-1,1,-1)
 d=sum(x*s for x,s in zip(p,sig));w=sum(x*s for x,s in zip(p,eps));j=sum(x*s*t for x,s,t in zip(p,sig,eps))
 H=Q(0)
 for s in [-1,1]:
  den=1+s*d;num=w+s*j
  assert abs(num)<=den
  if den:H+=num*num/(2*den)
  else:assert num==0
 S2=w*w+j*j
 assert S2/2<=H and H>=w*w
 assert abs(H-S2)<=abs(d)*max(abs(w),abs(j))
 if abs(d)<1:assert H==w*w+(j-d*w)**2/(1-d*d)
 else:assert H==w*w
 cnt+=1
print(f"PASS {cnt} exact probability tables including saturated sign. Algebra only; no physical samples.")
