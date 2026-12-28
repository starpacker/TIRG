"""Sharper rigorous physical Gibbs comparison of B short-window leading coefficient.
Both partition and squared-weight moment independently tilt the Gaussian precision."""
from mh_weak_B_short_time_selection import *
from math import nextafter,inf
def wick_mom(c,weights=C,finite_damping=False):
 s=[1/(F(int(k))+c) for k in K];raw=defaultdict(F)
 # For finite propagation surrogate λ_a,λ_b use exact rational physical reference D=1-.001*(K+1.7).
 # τ_l=sum_{j=0}^3 λ_a^j λ_b^(3-j) /4, weighted T average.
 wc=[]
 for l in range(3):
  if finite_damping:
   ks=[9,18,45];Db=[1-F(1,1000)*(k+F(17,10))for k in ks];aa=Db[(l+1)%3]*Db[(l+2)%3];bb=Db[l]
   wc.append(weights[l]*sum(aa**j*bb**(3-j)for j in range(4))/4)
  else:wc.append(weights[l])
 wgt=[2*x-sum(wc)for x in wc]
 for T in tri:
  for l,r in enumerate(T):
   p,q=T[(l+1)%3],T[(l+2)%3]
   for i,j,val in fcoef[r]:raw[tuple(sorted((p,q,i,j)))]+=wgt[l]*val/len(tri)
 pol=defaultdict(F)
 for t,v in raw.items():
  for u,k in wickify(t,s).items():pol[u]+=v*k
 mean=pol.pop((),F(0));var=F(0)
 for t,co in pol.items():
  norm0=F(1)
  for n in Counter(t).values():norm0*=factorial(n)
  for k in t:norm0*=s[k]
  var+=co*co*norm0
 return mean,var
def cache_trial(c):
 s=[1/(F(int(k))+c)for k in K];m=sum(s);sp=defaultdict(F);tt=defaultdict(F);det=I(1)
 for i,p in enumerate(W):
  det*=fi(F(int(K[i]))+c)
  for j,q in enumerate(W):
   kk=tuple(p-q);sp[kk]+=s[i]*s[j];tt[kk]+=s[i]**2*s[j]
 return m,sum(q*q for q in s),sum(q**3 for q in s),sum(v*v for v in sp.values()),sum(v**3 for v in sp.values()),sum(tt[k]*sp[k]for k in sp),det
def trial_moment(c,target,order,table):
 m,h2,h3,S2,S3,C0,det=table[c]
 # E_gamma_target exp(order*((target-1)R/2-u_orig*phi^4/24)), u_orig=1
 A=(c+F(order-1)*target-order)/2;u=F(order)
 b=A-u*m/4;d=A*m-u*m*m/8
 v2=2*b*b*h2+u*u*S2/24
 v3=8*b**3*h3-3*b*b*u*h2*h2+b*u*u*C0-u**3*S3/8
 L=6*A*A/u-d
 # if A<0 radial max at 0 would be tighter, general bound still correct.
 pre=iv.sqrt(table[target][-1]/det)*iv.exp(fi(d))
 assert L>0
 kappa=(iv.exp(fi(L))-1-fi(L))/fi(L)**2
 return pre*fi(1+v2/2+v3/6),pre*(1+kappa*fi(v2))
def run():
 targets=[F(i,10)for i in range(13,36)]
 refs=[F(i,10)for i in range(12,61)]
 table={c:cache_trial(c)for c in set(targets+refs)}
 rows=[]
 for target in targets:
  lows=[(trial_moment(c,target,1,table)[0],c)for c in refs]
  ups=[(trial_moment(c,target,2,table)[1],c)for c in refs]
  zl,c1=max(lows,key=lambda z:float(z[0].a));up,c2=min(ups,key=lambda z:float(z[0].b))
  cv=iv.sqrt(up/zl**2-1);row=dict(target=float(target),normalizer_lower=nextafter(float(zl.a),-inf),weight_second_upper=nextafter(float(up.b),inf),CV_upper=nextafter(float(cv.b),inf),ref1=float(c1),ref2=float(c2))
  for dam in (False,True):
   mean,var=wick_mom(target,finite_damping=dam);err=iv.sqrt(fi(var))*cv
   row['finite_damping'if dam else 'short']=dict(gaussian_mean=float(mean),gaussian_sd=sqrt(float(var)),lower=nextafter(float((fi(mean)-err).a),-inf),upper=nextafter(float((fi(mean)+err).b),inf))
  rows.append(row)
 out=dict(scope='strict actual quartic Gibbs expectation bounds, finite damping is only a particular signed static polynomial not actual finite-step response',rows=rows,best_short=max(rows,key=lambda r:r['short']['lower']),best_damping=max(rows,key=lambda r:r['finite_damping']['lower']))
 (Path(__file__).parent/'MH_WEAK_B_SHORT_TIME_REFINE.json').write_text(json.dumps(out,indent=2)+'\n');print(out['best_short']);print(out['best_damping'])
if __name__=='__main__':run()
