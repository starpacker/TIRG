"""True original MH force-line Hermite gate moments (orders 0..3)
plus frozen B one-edge witness conditional quadrature. Mathematical inputs only."""
import math,json
import numpy as np
from pathlib import Path
from scipy.integrate import quad
from scipy.special import ndtr,ndtri
from scipy.stats import qmc
from numpy.polynomial.polynomial import polyval,polyroots,polyder
from mh_hold_score_interval_line import F, I,iv,ivrat,pv,deriv,rng,bounds,S,force,G,sm,dot as rdot,coeffs
from mh_hold_score_force_line import gate_poly,realvec,coords,phi
from mh_augmented_direction_covariance import W,K,Q,ix,h,n,N,cells,model,dot,loggate
from mh_weak_B_short_time_selection import tri,C as C0
from scipy.special import eval_hermitenorm
HERE=Path(__file__).parent
iv.dps=45
herm=[[I(1)],[I(0),I(1)],[I(-1),I(0),I(1)],[I(0),I(-3),I(0),I(1)]]
triidx=np.array(tri)
dr=np.array([1-.001*(k+1.7)for k in (9,18,45)])
zeta=np.array([sum((dr[(l+1)%3]*dr[(l+2)%3])**j*dr[l]**(3-j)for j in range(4))/4 for l in range(3)])
C=np.array([float(c)for c in C0])*zeta
def hp(c,z):return pv(c,z)
def dens(z):return iv.exp(-z*z/2)/iv.sqrt(2*iv.pi)
def tail(n,L):
 # ∫_L^∞ z^n phi, all upper; initial Mills and exact first moment.
 if n==0:return dens(I(L))/L
 if n==1:return dens(I(L))
 return L**(n-1)*dens(I(L))+(n-1)*tail(n-2,L)
def integrate_interval(c,N,L=10):
 result=[I(0)for _ in range(4)];dc=deriv(c);dd=deriv(dc);nk=0;one=I(1);zero=I(0);step=ivrat(F(2*L,N))
 for j in range(N):
  a=ivrat(F(-L)+F(2*L*j,N));b=a+step;z=rng(a,b);m=(a+b)/2;val=pv(c,z)
  if val.a>=0:continue
  if val.b<0:
   E=iv.exp(val);beta=1-E;dp=-E*pv(dc,z);ddp=-E*(pv(dd,z)+pv(dc,z)**2)
   D=dens(z);f=D*beta;fp=D*(dp-z*beta);fpp=D*((z*z-1)*beta-2*z*dp+ddp)
   mid=dens(m)*(1-iv.exp(pv(c,m)))
   for j,p in enumerate(herm):
    g2=hp(p,z)*fpp+2*hp(deriv(p),z)*fp+hp(deriv(deriv(p)),z)*f
    rad=abs(g2).b*step**3/24
    result[j]+=step*hp(p,m)*mid+rng(-rad,rad)
  else:
   nk+=1;beta=rng(zero,1-iv.exp(val.a));d=dens(z)
   for j,p in enumerate(herm):result[j]+=step*hp(p,z)*d*beta
 # |He_j(z)| polynomial coefficientwise envelope on both tails.
 for j,p in enumerate(herm):
  tau=2*sum(abs(c0)*tail(k,L)for k,c0 in enumerate(p))
  result[j]+=rng(zero,tau) if j==0 else rng(-tau,tau)
 return result,nk
def rational_lines():
 x={(0,0,0):F(1,7)}
 for p,z in [((1,0,0),F(3,10)),((0,1,0),F(1,5)),((2,1,0),F(1,9)),((1,1,1),F(1,11))]:
  x[p]=z;x[tuple(-t for t in p)]=z
 f=force(x);fn=rdot(f,f);Gx=G(x);d={p:F(1 if (sum(abs(v)for v in p)+abs(p[0]))%2 else -1,21)for p in S}
 d=sm((d,1),(f,-rdot(d,f)/fn));assert rdot(d,f)==0
 rows=[]
 from mh_hold_score_interval_line import h as hr
 for scale in (F(1),F(0)):
  y0=sm((x,1),(Gx,-hr),(d,scale));co=coeffs(x,y0,f,Gx);kap=iv.sqrt(ivrat(2*hr/fn));c=[ivrat(q)*kap**i for i,q in enumerate(co)]
  cf=np.array([float(z.mid)for z in c]);m0=integrate_float(cf)
  rr=[]
  for N0 in (2048,8192):
   vals,nk=integrate_interval(c,N0)
   for i,v in enumerate(vals):
    # float independent quadrature is diagnostic only, interval is rigorous.
    assert bounds(v)[0]-1e-13<=m0[i]<=bounds(v)[1]+1e-13
   rr.append(dict(cells=N0,kink_cells=nk,intervals=list(map(bounds,vals)),midpoint_diagnostic=m0.tolist()))
  rows.append(dict(transverse_scale=float(scale),rows=rr))
 return rows
def integrate_float(c):
 # Real polynomial roots only partition actual negative-gate branch; independent numerical diagnostic.
 rr=polyroots(c);cut=[-10.]+sorted(float(z.real)for z in rr if abs(z.imag)<1e-8 and -10<z.real<10)+[10.]
 vals=np.zeros(4)
 for a,b in zip(cut[:-1],cut[1:]):
  if polyval((a+b)/2,c)>=0:continue
  for j in range(4):
   v,e=quad(lambda z:phi(z)*eval_hermitenorm(j,z)*(-np.expm1(min(0.,polyval(z,c)))),a,b,epsabs=2e-12,epsrel=3e-10)
   vals[j]+=v
 return vals
def Wcoeff(x,y,e):
 X=x[triidx];Y=y[triidx];E=e[triidx];co=np.zeros(3)
 for l in range(3):
  p=(l+1)%3;q=(l+2)%3
  a=X[:,p]*X[:,q];b=X[:,l]
  co[0]+=C[l]*np.mean((a*Y[:,l]-b*Y[:,p]*Y[:,q]).real)
  co[1]+=C[l]*np.mean((a*E[:,l]-b*(E[:,p]*Y[:,q]+Y[:,p]*E[:,q])).real)
  co[2]-=C[l]*np.mean((b*E[:,p]*E[:,q]).real)
 # Hermite instead of powers
 co[0]+=co[2]
 return co
def run(root,lg):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));sw=0.;vals=[];weights=[];check=[]
 for z in Z:
  x=realvec(z[:123])/np.sqrt(Q+.7);Gx,f,U=model(x);nf=np.sqrt(dot(f,f));e0=f/nf;e=math.sqrt(2*h)*e0
  # the same source and Gaussian vector are used for scalar raw and Rao-Blackwellized estimates
  z0=realvec(z[123:]);t=dot(e0,z0);w=z0-t*e0;y0=x-h*Gx+math.sqrt(2*h)*w
  c=gate_poly(x,y0,e,Gx,U);m=integrate_float(c);w0,w1,w2=Wcoeff(x,y0,e);k=nf/math.sqrt(2*h)
  y=y0+t*e;raw=k*t*(w0+w1*t+w2*(t*t-1))*np.exp(min(0.,polyval(t,c)))
  # independent true actual Fourier kernel comparison (no interpolation)
  if len(vals)<16:check.append(abs(polyval(t,c)-loggate(x,y)))
  values=[raw,k*(w1-w0*m[1]-w1*(m[0]+m[2])-w2*(m[3]+2*m[1])),k*w1,k*w1*m[0],k*w0*m[1],k*w1*m[2],k*w2*(m[3]+2*m[1]),-k*(w0*m[1]+w1*m[2]+w2*m[3]),k*w2*m[1],*m]
  X=np.zeros((n,n,n),complex);X[cells]=x;field=(np.fft.ifftn(X)*N).real;wt=np.exp(.7*dot(x,x)/2-np.mean(field**4)/24)
  vals.append(values);weights.append(wt);sw+=wt
 a=np.array(vals);w=np.array(weights);v=(w@a)/sw;sd=np.sqrt(np.maximum(0.,w@(a*a)/sw-v*v))
 return dict(root=root,nodes=len(Z),means=v.tolist(),SD=sd.tolist(),max_gate_polynomial_error=max(check),variance_reduction_raw_to_full=float(sd[0]/sd[1]))
if __name__=='__main__':
 lines=rational_lines();print('rational lines',lines,flush=True);out=[]
 for root in (60251,60252):
  r=run(root,10);out.append(r);print(r,flush=True)
  (HERE/'MH_WEAK_B_GATE_HERMITE_LINE.json').write_text(json.dumps(dict(scope='strict individual rational gate-line moments; full actual source/transverse mathematical QMC development only, no population sign certificate',labels=['raw J/h','conditional J/h','ungated first','R*w1','M1*w0','M2*w1','(M3+2M1)*w2','gate derivative only','M1*w2','M0','M1','M2','M3'],lines=lines,runs=out),indent=2)+'\n')
