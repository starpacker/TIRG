from pathlib import Path
import sys,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research214'))
from new import radial,R,iv
r=R('.358')
for n in [4,6,8,10,12,14]:
 j=n+1
 def mom(k):
  v=[(x*iv.sqrt(R('2e-7')))**k for x,p in radial.data]
  a=v[0]+sum(p*(b-a) for (x,p),a,b in zip(radial.data[1:],v,v[1:]))
  return (200*iv.sqrt(R("2e-7")))**k+a*math.prod(range(123,123+2*k,2))
 C=1/(2*iv.sqrt(math.factorial(j)*(1-r*r/(j+1))))
 cost=64*C*(mom(j)+R('.229')*iv.sqrt(mom(2*j)))
 print(n,cost.b)
