import numpy as np,json
rng=np.random.default_rng(80721)
N=2000
worst=0.;best_low=1e300
for n in [np.array([1,-2,1]),np.array([1,1,-1])]:
 for i in range(N):
  a=np.exp(rng.uniform(-10,10,3))
  chi=rng.uniform(-np.pi,np.pi)
  S=np.sum(n*n/a)
  dl=-chi*n/a/S
  assert abs(np.dot(n,dl)+chi)<1e-10
  cost=2*np.sum(a*(1-np.cos(dl)))
  lower=4/np.pi**2*chi**2/S;upper=chi**2/S
  assert cost<=upper+1e-10*max(1,upper)
  assert cost>=lower-1e-10*max(1,lower)
  # independent arbitrarily winding feasible choice validates lower.
  d=rng.uniform(-np.pi,np.pi,3)
  d[-1]=(-chi+2*np.pi*rng.integers(-2,3)-np.dot(n[:-1],d[:-1]))/n[-1]
  cost2=2*np.sum(a*(1-np.cos(d)))
  assert cost2>=lower-1e-10*max(1,lower)
  worst=max(worst,cost-upper)
print(json.dumps({'scope':'deterministic algebra/synthetic sanity, not physical model','feasible_random_checks':4*N,'upper_error':worst},indent=2))
