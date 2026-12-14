from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research162/result.py').read_text().split("exec((root/'research114")[0].replace('.000040908','.000040614'))
assert loss<R('.00374821')
from mpmath import iv
iv.dps=110
from math import comb
def even(n,rho):
 a=iv.log((1+iv.sqrt(1-rho*rho))/rho)
 # cosine Taylor lower 1-v/2+v^2/24-v^3/720 on [0,8a]
 assert 8*a<1
 # exact monomial integrals
 t=iv.atan2(8,1)
 J=[t]
 for j in range(1,3*n+1):
  t=R(8)**(2*j-1)/(2*j-1)-t
  J.append(t)
 c=[R(1)]
 for _ in range(n):
  y=[R(0)]*(len(c)+3)
  for j,v in enumerate(c):
   for k,w in enumerate([1,-a*a/2,a**4/24,-a**6/720]):y[j+k]+=v*w
  c=y
 return rho**n/iv.pi*sum(v*t for v,t in zip(c,J))
p=even(94,1-R('.00374821'))
print(p)
assert p>R('.20017')
