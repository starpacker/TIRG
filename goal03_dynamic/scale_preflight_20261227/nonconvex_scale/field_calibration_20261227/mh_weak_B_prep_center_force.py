"""Exact constant-force conjugacy and centered-source H^-1 bound.
Original true MH; constant part of proposal tangent only, no model replacement."""
from mh_weak_B_prep_Hminus1_bound import *
def centered(c):
 s=[1/(F(int(k))+c)for k in K];mu0=sum(u*s[i]for i,j,u in fcoef[61]if i+j==122)
 raw=defaultdict(F)
 for k,lst in fcoef.items():
  for i,j,u in lst:
   for p,q,w in fcoef[122-k]:raw[tuple(sorted((i,j,p,q)))]+=u*w
 for i,j,u in fcoef[61]:raw[tuple(sorted((i,j))) ]-=2*mu0*u
 raw[()]+=mu0*mu0
 pol=defaultdict(F)
 for t,z in raw.items():
  for u,k in wickify(t,s).items():pol[u]+=z*k
 mean=pol.pop((),F(0));var=F(0)
 for t,z in pol.items():
  n=F(1)
  for j in Counter(t).values():n*=factorial(j)
  for k in t:n*=s[k]
  var+=z*z*n
 return mu0,mean,var,len(raw),len(pol)
def main():
 c=F(18,10);m,e,v,nr,nw=centered(c);cv=I('.3509560911962083');bound=fi(e)+cv*iv.sqrt(fi(v));s=iv.sqrt(I('.001')*bound)
 rows=[]
 for n in (48,52,56,60):
  k=spectral_max(n);rows.append(dict(n=n,Hn_centered_L2_upper=nextafter(float((s*k).b),inf)))
 out=dict(scope='original actual MH proposal tangent constant-gradient exact separation, centered H^-1 bound, not full prep bound',constant_force=float(m),constant_force_rational=[m.numerator,m.denominator],gaussian_centered_force2_mean=float(e),gaussian_centered_force2_variance=float(v),actual_centered_force2_upper=nextafter(float(bound.b),inf),centered_S_Hminus1_upper=nextafter(float(s.b),inf),rows=rows,raw_monomials=nr,wick_monomials=nw)
 print(out,flush=True);Path('MH_WEAK_B_PREP_CENTER_FORCE.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
