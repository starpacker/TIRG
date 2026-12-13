import numpy as np,itertools
K=np.array([k for k in itertools.product(range(-3,4),repeat=3) if 0<np.dot(k,k)<=9])*3
t=(K*K).sum(1)
for a in [10,14,16,17,18]:
 w=2*a*(1+t)-a*a
 for output in [False,True]:
  from collections import defaultdict
  r=defaultdict(list)
  for i,k in enumerate(K):
   j=np.sum((K+k)**2,1)<=81
   u=(K@k)**2/(w[i]*t)
   for l,v in zip((K+k)[j],u[j]):r[l@l].append(v)
  print(a,[(int(k),round(sum(v)/max(1,sum(t==k)),2),round(max(v)*max(1,sum(t==k)),2)) for k,v in sorted(r.items())]);break
print(t.sum())
