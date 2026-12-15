"""Conservative counts under integer upper approximations to pair rates."""
from exterior import counts
for cut in (1113,2892):
 n=[1]+[0]*cut
 for k,a in counts.items():
  assert a%2==0
  for j in range(a//2):
   rate=2*k+6
   for i in range(rate,cut):n[i]+=n[i-rate]
 # remove all products with zero, one, or two powers
 print('cut',cut,'invariant directions at least',(sum(n)-1-61-61*62//2+47)//48)
