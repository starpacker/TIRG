import numpy as np
rng=np.random.default_rng(590)
n=11
p=rng.uniform(size=n);p/=p.sum()
K=rng.uniform(size=(n,n));K/=K.sum(1,keepdims=True)
h=rng.uniform(-1,1,n)
powers=[np.linalg.matrix_power(K,i) for i in range(65)]
m=p@(powers[64]-powers[48])@h
for degree in (0,1,3,10,32):
 u=[powers[min(j,degree)]@h for j in range(65)]
 r=[K@u[j]-u[j+1] for j in range(64)]
 for lag in (0,1,3,8):
  v=[p@powers[min(j,lag)] for j in range(65)]
  e=[v[j]@K-v[j+1] for j in range(64)]
  total=err=exact=0
  for N,sign in [(64,1),(48,-1)]:
   total+=sign*(p@u[N]+sum(v[N-1-j]@r[j] for j in range(N)))
   for a in range(N-1):
    for b in range(N-a-1):
     exact+=sign*e[a]@powers[N-2-a-b]@r[b]
     err+=abs(e[a]).sum()*np.ptp(r[b])/2
  assert abs(total+exact-m)<1e-11 and abs(m-total)<=err+1e-12
  print(degree,lag,abs(total-m),err)
