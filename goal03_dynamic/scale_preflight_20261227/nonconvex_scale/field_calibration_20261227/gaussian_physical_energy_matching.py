"""Gauge-invariant Gaussian physical active stationary weak matching.
Exact rational finite Fourier identities R<=12, deterministic large R sums.
No physical trajectories and no interacting inference.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from pathlib import Path
import numpy as np,json,math
m=F(6547816333015511,2251799813685248)
def K(p):return 9*sum(v*v for v in p)
def exact(R,k):
 W=[p for p in product(range(-R,R+1),repeat=3) if K(p)<=9*R*R];S=set(W);kk=K(k)
 shell=Counter(K(p)for p in W);pair=Counter()
 for p in W:
  q=tuple(-x-y for x,y in zip(k,p))
  if q in S:pair[(K(p),K(q))]+=1
 s0=sum(F(n*a)/(a+m)**2 for a,n in shell.items())
 cross=F(0);evar=F(0);mass=F(0);wick_alt=F(0)
 for (a,b),n in pair.items():
  c0=F(a+b-kk,2);c1=F(kk+b-a,2);c2=F(kk+a-b,2)
  num=(kk+a+b)**2-2*(kk*kk+a*a+b*b)+m*(kk+a+b)
  assert num>=0
  cross+=F(n,2)*num/((kk+m)*(a+m)*(b+m)*(kk+a+b+3*m))
  wick_alt+=n*(c0/((a+m)*(b+m))+c1/((kk+m)*(b+m))+c2/((kk+m)*(a+m)))/(kk+a+b+3*m)
  evar+=F(n,2)/((a+m)*(b+m));mass+=n*c0/((a+m)*(b+m))
 assert cross==wick_alt
 D=s0-mass
 # independent zero-extended shift squared: k sign immaterial.
 total=F(0)
 for p in S|{tuple(x+y for x,y in zip(q,k))for q in S}:
  q=tuple(x-y for x,y in zip(p,k))
  v=[F(3*x)/(K(p)+m) if p in S else F(0)for x in p]
  w=[F(3*x)/(K(q)+m) if q in S else F(0)for x in q]
  total+=sum((x-y)**2 for x,y in zip(v,w))/2
 assert D==total and (D>0)==(kk>0)
 g=math.sqrt(3/(2500*R))
 return dict(R=R,k=k,mode_count=len(W),pair_count=sum(pair.values()),energy_var=float(evar),cross_derivative=float(cross),p_per_g=float(cross/evar),p_weak_physical=g*float(cross/evar),calibrated_mass_response_D=float(D),mass_mean_derivative_per_g=float(D/(kk+m)),exact=True,cross_exact=str(cross)if R<=5 else None,D_exact=str(D)if R<=5 else None)
def large(R,k):
 a=np.arange(-R,R+1,dtype=np.int32);W=np.stack(np.meshgrid(a,a,a,indexing='ij'),axis=-1).reshape(-1,3);Kp=9*(W*W).sum(1);W=W[Kp<=9*R*R];Kp=9*(W*W).sum(1);k=np.array(k);Kk=9*(k*k).sum();mf=float(m)
 Q=-k-W;Kq=9*(Q*Q).sum(1);mask=Kq<=9*R*R
 P=Kp[mask].astype(float);Q=Kq[mask].astype(float)
 num=(P+Q+Kk)**2-2*(P**2+Q**2+Kk**2)+mf*(P+Q+Kk)
 xv=.5*np.sum(num/((Kk+mf)*(P+mf)*(Q+mf)*(P+Q+Kk+3*mf)));ev=.5*np.sum(1/((P+mf)*(Q+mf)))
 # cancellation-free D with both missing sides by symmetry
 q=W-k;Kq0=9*(q*q).sum(1);ok=Kq0<=9*R*R
 v=3*W/(Kp[:,None]+mf);w=3*q[ok]/(Kq0[ok,None]+mf)
 D=.5*np.sum((v[ok]-w)**2)+np.sum(v[~ok]**2)
 return dict(R=R,k=k.tolist(),mode_count=len(W),pair_count=len(P),energy_var=ev,cross_derivative=xv,p_per_g=xv/ev,p_weak_physical=math.sqrt(3/(2500*R))*xv/ev,calibrated_mass_response_D=D,mass_mean_derivative_per_g=D/(Kk+mf),boundary_mass_term=np.sum(v[~ok]**2),boundary_limit=math.pi*np.linalg.norm(k)/9,exact=False)
def main():
 rows=[]
 for R in (3,4,5,8,12,16,24,32,48,64):
  for k in ((0,0,0),(1,0,0),(1,1,0),(1,2,0)):
   r=exact(R,k)if R<=12 else large(R,k)
   if R<=12:
    z=large(R,k)
    for key in ('energy_var','cross_derivative','p_per_g','calibrated_mass_response_D'):
     assert abs(z[key]-r[key])<5e-12,(R,k,key,z[key],r[key])
   rows.append(r);print({k:r[k]for k in ('R','k','p_per_g','calibrated_mass_response_D')},flush=True)
  Path('GAUSSIAN_PHYSICAL_ENERGY_MATCHING.json').write_text(json.dumps(dict(scope='Gaussian physical active weak stationary moment/physical mass susceptibility, no original interacting finite-drive claim, no sampling',m=str(m),rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
