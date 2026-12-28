"""Actual preparation source H^{-1} bound via exact Gaussian force-square moments."""
from mh_weak_B_short_time_refine import *
from mpmath import iv
from math import nextafter,inf
iv.dps=50;I=iv.mpf
def exact_f2(c):
 s=[1/(F(int(k))+c)for k in K];raw=defaultdict(F)
 for k,lst in fcoef.items():
  for i,j,u in lst:
   for p,q,v in fcoef[122-k]:raw[tuple(sorted((i,j,p,q)))]+=u*v
 pol=defaultdict(F)
 for t,z in raw.items():
  for u,k in wickify(t,s).items():pol[u]+=z*k
 mean=pol.pop((),F(0));var=F(0)
 for t,z in pol.items():
  n=F(1)
  for j in Counter(t).values():n*=factorial(j)
  for k in t:n*=s[k]
  var+=z*z*n
 return mean,var,len(raw),len(pol)
def spectral_max(n,N0=8192):
 # finite grid plus monotone-safe interval arithmetic for maximum of
 # (1-lambda^n)/sqrt(1-lambda), lambda in [0,1]. Near 1 use n sqrt(1-lambda).
 bound=I(1)
 for j in range(N0):
  l=I(j)/N0;u=I(j+1)/N0
  # numerator <=1-l^n, denominator>=sqrt(1-u)
  b1=I(n)*iv.sqrt(1-l)
  b2=1/iv.sqrt(1-u) if j+1<N0 else b1
  b3=(1-l**n)/iv.sqrt(1-u) if j+1<N0 else b1
  v=min(float(b.a) if False else float(b.b) for b in (b1,b2,b3))
  if v>float(bound.b):bound=I(nextafter(v,inf))
 return bound
def main():
 mu,v,nraw,nwick=exact_f2(F(18,10));cv=I('.3509560911962083');force=fi(mu)+cv*iv.sqrt(fi(v));A=I('.0005')*force
 S=iv.sqrt(2*A); rows=[]
 for n in (48,52,56,60):
  k=spectral_max(n);rows.append(dict(n=n,sharp_grid_factor_upper=nextafter(float(k.b),inf),Hn_L2_upper=nextafter(float((S*k).b),inf),Hn_rough_upper=nextafter(float((S*iv.sqrt(I(n))).b),inf),gauge_residual_Hn_upper=nextafter(float((iv.sqrt(I('.008907')/2)*k).b),inf)))
 r=dict(scope='strict real original passive source H^-1/Fourier moment bound; no preparation coefficient certification',raw_monomials=nraw,wick_monomials=nwick,gaussian_force2_mean=float(mu),gaussian_force2_variance=float(v),actual_force2_upper=nextafter(float(force.b),inf),actual_E_t_f2_upper=nextafter(float(A.b),inf),S_Hminus1_upper=nextafter(float(S.b),inf),rows=rows)
 print(r,flush=True);Path('MH_WEAK_B_PREP_HMINUS1_BOUND.json').write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':main()
