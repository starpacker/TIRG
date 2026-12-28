"""Directed interval line integration for one exact rational original Fourier source and transverse displacement.
No population estimate: this is a mathematical single line, not a physical acquisition."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import comb,nextafter,inf
from pathlib import Path
import json
from mpmath import iv
iv.dps=45
I=iv.mpf
S={p for p in product(range(-3,4),repeat=3) if sum(z*z for z in p)<=9}
h=F(1,1000);g=F(1,50);Q={p:1+9*sum(z*z for z in p) for p in S}
def add(p,q):return tuple(x+y for x,y in zip(p,q))
def sm(*items):
 d=defaultdict(F)
 for x,k in items:
  for p,z in x.items():d[p]+=k*z
 return {p:z for p,z in d.items() if z}
def cv(x,y,limit=None):
 d=defaultdict(F)
 for p,a in x.items():
  for q,b in y.items():
   r=add(p,q)
   if limit is None or r in limit:d[r]+=a*b
 return {p:z for p,z in d.items() if z}
def dot(x,y,weight=None):return sum(a*y.get(p,0)*(weight[p]if weight else 1) for p,a in x.items())
def force(x):
 d=defaultdict(F)
 for p,a in x.items():
  for q,b in x.items():
   r=add(p,q)
   if r in S:d[r]-=9*g*sum(u*v for u,v in zip(p,q))*a*b
 return {p:z for p,z in d.items() if z}
def G(x):return sm(({p:Q[p]*z for p,z in x.items()},1),(cv(cv(x,x),x,S),F(1,6)))
def sqpoly(ps,weight=None):
 d=[F(0)]*(2*len(ps)-1)
 for i,p in enumerate(ps):
  for j,q in enumerate(ps):d[i+j]+=dot(p,q,weight)
 return d
def coeffs(x,y0,f,Gx):
 A=cv(y0,y0);B=cv(y0,f);C=cv(f,f)
 gy=[sm(({p:Q[p]*z for p,z in y0.items()},1),(cv(A,y0,S),F(1,6))),sm(({p:Q[p]*z for p,z in f.items()},1),(cv(A,f,S),F(1,2))),sm((cv(C,y0,S),F(1,2))),sm((cv(C,f,S),F(1,6)))]
 u=sqpoly([A,sm((B,2)),C]);u=[z/24 for z in u]
 qq=sqpoly([y0,f],Q)
 for j in range(3):u[j]+=qq[j]/2
 U=dot(x,x,Q)/2+dot(cv(x,x),cv(x,x))/24
 forward=[sm((y0,1),(x,-1),(Gx,h)),f];reverse=[sm((x,1),(y0,-1),(gy[0],h)),sm((f,-1),(gy[1],h)),sm((gy[2],h)),sm((gy[3],h))]
 u+= [F(0),F(0)]
 z=[-a-b/(4*h)for a,b in zip(u,sqpoly(reverse))]
 z[0]+=U
 for j,q in enumerate(sqpoly(forward)):z[j]+=q/(4*h)
 return z
def ivrat(x):return I(x.numerator)/x.denominator
def pv(c,z):
 out=I(0)
 for v in c[::-1]:out=out*z+v
 return out
def deriv(c):return [j*x for j,x in enumerate(c) if j]
def rng(a,b):return I([a.a,b.b])
def bounds(z):return [nextafter(float(z.a),-inf),nextafter(float(z.b),inf)]
def integrate(c,N):
 # Exact dyadic interval grid. A midpoint integral with interval second derivative
 # remainder on sign-definite intervals, range enclosure on gate kinks.
 L=10;step=ivrat(F(2*L,N));P=I(0);M=I(0);dc=deriv(c);dd=deriv(dc);n_kink=0;one=I(1);zero=I(0)
 def dens(z):return iv.exp(-z*z/2)/iv.sqrt(2*iv.pi)
 for j in range(N):
  a=ivrat(F(-L)+F(2*L*j,N));b=a+step;z=rng(a,b);m=(a+b)/2;val=pv(c,z)
  if val.a>=0:continue
  if val.b<0:
   E=iv.exp(val);beta=1-E;dp=-E*pv(dc,z);ddp=-E*(pv(dd,z)+pv(dc,z)**2)
   D=dens(z);g1=D*(dp-z*beta);g2=D*((z*z-1)*beta-2*z*dp+ddp)
   mid=dens(m)*(1-iv.exp(pv(c,m)));g2abs=abs(g2).b;m2abs=abs(2*g1+z*g2).b
   radius=g2abs*step**3/24;radius1=m2abs*step**3/24
   P+=step*mid+rng(-radius,radius);M+=step*m*mid+rng(-radius1,radius1)
  else:
   n_kink+=1;beta=rng(zero,1-iv.exp(val.a));d=dens(z);P+=step*d*beta;M+=step*z*d*beta
 # Tail: Mills bound probability <=2 phi(L)/L; absolute signed first moment <=2 phi(L).
 tail=2*dens(I(L));P+=rng(zero,tail/L);M+=rng(-tail,tail)
 return P,M,n_kink
def main():
 x={(0,0,0):F(1,7)}
 for p,z in [((1,0,0),F(3,10)),((0,1,0),F(1,5)),((2,1,0),F(1,9)),((1,1,1),F(1,11))]:
  x[p]=z;x[tuple(-t for t in p)]=z
 f=force(x);fn=dot(f,f);Gx=G(x)
 # exact perpendicular displacement, not a random trajectory or measurement.
 d={p:F(1 if (sum(abs(v) for v in p)+abs(p[0]))%2 else -1,21) for p in S}
 d=sm((d,1),(f,-dot(d,f)/fn));assert dot(d,f)==0
 lines=[]
 for scale in (F(1),F(0)):
  y0=sm((x,1),(Gx,-h),(d,scale));co=coeffs(x,y0,f,Gx)
  kap=iv.sqrt(ivrat(2*h/fn));c=[ivrat(q)*kap**i for i,q in enumerate(co)]
  print('coefficient intervals',list(map(bounds,c)),flush=True)
  rows=[]
  for n in (512,2048,8192):
   r,m,k=integrate(c,n);tau=iv.sqrt(ivrat(h*fn/2))*m/r if r.a>0 else None
   row=dict(cells=n,kink_cells=k,hold_prob=bounds(r),normalized_first=bounds(m),conditional_score=bounds(tau) if tau is not None else None)
   rows.append(row);print(row,flush=True)
   if n>=2048 and tau is not None and tau.a*tau.b>0 and float((abs(tau.delta)/abs(tau)).b)<.005:break
  from mh_augmented_direction_covariance import W as FW,model,loggate
  import numpy as np
  xx=np.array([float(x.get(tuple(p),0)) for p in FW],complex);yy=np.array([float(y0.get(tuple(p),0)) for p in FW],complex);ff=np.array([float(f.get(tuple(p),0)) for p in FW],complex)
  Gf,Ff,Uf=model(xx);assert np.max(abs(Ff-ff))<1e-12
  errs=[abs(loggate(xx,yy+float(kap.mid)*z*ff)-float(pv(c,I(z)).mid)) for z in [-3.,-1.,0.,1.,3.]]
  assert max(errs)<1e-10
  lines.append(dict(fft_crosscheck_error=max(errs),delta_perp_norm=float(dot(d,d))**.5*float(scale),coefficients=list(map(bounds,c)),intervals=rows))
 out=dict(scope='directed arithmetic, exact rational source and perpendicular displacement, mathematical lines only',force_norm=float(fn)**.5,lines=lines)
 (Path(__file__).parent/'MH_HOLD_SCORE_INTERVAL_LINE_CHECK.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
