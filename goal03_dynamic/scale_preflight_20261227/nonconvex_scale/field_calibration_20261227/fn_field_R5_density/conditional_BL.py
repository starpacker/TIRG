"""Rigorous upper second Gibbs weight via zero-mode conditional Gaussian BL.
All integration is deterministic outward interval upper Riemann with tails.
Original R5 515 modes, no physical observations.
"""
from pathlib import Path
from fractions import Fraction as F
from math import nextafter,inf
import numpy as np,json,time
from mpmath import iv
from r5_moments import W,K,N,r,u,I,lo,hi,cached,moments,lower
iv.dps=50;P=Path(__file__).parent
# Directed scalar exponent precomputed on exact rational cells. For positive
# sums of certified upper endpoints, binary64 gamma guard much larger than
# arithmetic error (at most ~8000 products/addends), absolute tiny guard
# covers subnormal underflow. No cancellation in inner integral.
EPS=1e-9;TINY=1e-280
def upperfloat(z):return nextafter(float(z.b),inf)
def det(c):
 v=I(F(1))
 for k in K:v*=I(F(k)+c)
 return v
def compute(a,c,step=F(1,100),L=F(16),Z=F(10)):
 # q=2 density weight, change source Gaussian reference to c.
 A=(c+a-2*r)/2;U=u/12
 mh=sum(F(1)/(F(k)+c)for k in K if k>0);smax=1/(F(min(k for k in K if k>0))+c)
 lam=smax/mh;inv=1/lam;Gmax=A*A/(4*U) if A>0 else F(0)
 assert lam>0 and inv>1 and L*L>=2*A/U
 # t grid intervals via t² concavity; z grid [0,Z], symmetry doubles.
 nt=int(2*L/step);nz=int(Z/step);assert nt*step==2*L and nz*step==Z
 ti=np.arange(-int(L/step),int(L/step),dtype=np.int64);gup=[]
 for k in ti:
  x=F(int(k))*step;y=x+step
  l0=F(0)if x<=0<=y else min(x*x,y*y)
  h0=max(x*x,y*y);p=min(h0,max(l0,A/(2*U)))if A>0 else l0
  gup.append(upperfloat(iv.exp(I(lam*(A*p-U*p*p)))))
 gup=np.array(gup,dtype=np.float64)
 # distance between equal-width closed t/z intervals; gap=max(|k-j|-1,0)*step.
 nd=int(L/step)+nz+2;dist=np.array([upperfloat(iv.exp(-I((step*k)**2/(2*mh))))for k in range(nd)],dtype=np.float64)
 assert np.all(gup>=0) and np.all(np.isfinite(gup)) and np.all(dist>=0)
 # Inner tails outside [-L,L], using g(t)<=−U/2*t^4 and Gaussian<=1.
 # ∫_L∞ e^{-λU t^4/2} dt <= e^{-λU L^4/2}/(2λU L³).
 inner_tail=iv.exp(-I(lam*U*L**4/2))/I(lam*U*L**3)
 norm=1/iv.sqrt(2*iv.pi*I(mh));outer_norm=iv.sqrt(I(c)/(2*iv.pi))
 vals=[]
 for j in range(nz):
  z0=step*j
  ix=np.maximum(np.abs(ti-j)-1,0);assert np.max(ix)<nd
  # each exp endpoint is directed upward, nonnegative product/sum only.
  v=float(np.dot(gup,dist[ix]));v=nextafter(v*(1+EPS)+TINY,inf)
  inn=(I(step)*iv.mpf(v)+inner_tail)*norm
  # The interval's upper inner I(z) applies uniformly to all z in cell.
  out=iv.power(inn.b,I(inv))*iv.exp(-I(c*z0*z0/2))*outer_norm
  vals.append(out)
 integral=2*I(step)*sum(vals,iv.mpf(0))
 # Outer |z|>Z: inner ≤ exp(λ Gmax), so after power ≤exp(Gmax).
 # Gaussian Mills' upper 2*normal_density(Z)/(c Z).
 tail=2*iv.exp(I(Gmax-c*Z*Z/2))*outer_norm/I(c*Z)
 total=integral+tail
 pre=iv.sqrt(det(a)/det(c))
 # same physical normalizer lower from exact third-degree at c=3 and t=0.
 tab={F(3):cached(F(3)),a:(None,None,None,None,None,None,det(a))}
 if a==3:tab[F(3)]=cached(F(3))
 Zlo=lower(moments(F(3),a,1,tab))
 second=pre*total;ratio=second/Zlo**2
 row=dict(target=str(a),ref=str(c),lambda_BL=float(lam),effective_independent_power=float(inv),normalizer_lower=lo(Zlo),second_upper=hi(second),L2_density_upper=hi(iv.sqrt(ratio)),CV_upper=hi(iv.sqrt(ratio-1)),inner_tail_integral_upper=hi(inner_tail),outer_tail_upper=hi(tail),Riemann_cells=[nt,nz],step=str(step),t_limit=str(L),z_limit=str(Z),positive_sum_guard=EPS)
 print(row,flush=True);return row
if __name__=='__main__':
 a=F('2.9078145815721927')
 rows=[compute(a,F(9,5),F(1,100)),compute(a,F(9,5),F(1,200)),compute(F(2),F(12,5),F(1,200))]
 (P/'R5_CONDITIONAL_BL.json').write_text(json.dumps(dict(scope='rigorous global R5 Gibbs density L2 via zero-mode conditional Gaussian BL plus directed scalar integration, even passive continuous model only',rows=rows),indent=2)+'\n')
