"""Exact startup filter truncation and frozen trial residual diagnostic.
Original stationary passive MH, fixed 48/52/56/60 observation schedule.
No simulated trajectories or physical acquisitions."""
from fractions import Fraction as Fr
from math import comb, factorial, nextafter, inf
from collections import Counter
from mpmath import iv
from mh_weak_B_prep_signed_aggregate import *
from mh_weak_B_prep_signed_stein_exact_export import exact_F,ir
iv.dps=50
I=iv.mpf

def coeff():
 c=[Fr(0)]*60
 for n in (48,52,56,60):
  for j in range(n):
   for k in range(j%2,j+1,2):c[k]+=Fr(comb(j,(j+k)//2)*(1 if k==0 else 2),4*2**j)
 assert sum(c)==54
 return c

def up(x):return nextafter(float(x.b),inf)
def rigorous(tr):
 c=coeff()
 # Exact frozen coefficient construction in reference normal ordering.
 F=exact_F(tr)
 g=Fr(0)
 for t,x in F.items():
  assert F[tuple(sorted(122-i for i in t))]==x
  g+=x*x*math.prod(factorial(k) for k in Counter(t).values())
 # Pointwise unnormalized density ratio: log w <= 3/2 (0.7)^2.
 # Jensen on raw Gaussian action: E log w = .35 sum(v) - (sum(v))^2/8.
 sv=sum(1/(Fr(int(k))+Fr(17,10))for k in K)
 logZ=Fr(7,20)*sv-sv*sv/8
 dom=iv.exp(I('0.735')-ir(logZ))
 Fnorm=iv.sqrt(ir(g)*dom)
 S=I('.089214261288172')
 rows=[]
 for d in (16,20,24,28,30,36):
  tail=c[d+1:];eps=sum(tail)
  tv=tail[0]+sum(abs(a-b)for a,b in zip(tail,tail[1:]))+tail[-1]
  # sqrt(1-lambda) tail <= total variation / sqrt(2) via complex Abel summation
  weight=ir(tv)/iv.sqrt(2)
  rows.append(dict(d=d,uniform_tail_upper=up(ir(eps)),weighted_tail_upper=up(weight),pairing_error_upper=up(S*Fnorm*weight)))
 return dict(scope='strict compression only, for exact frozen F trial, actual K self-adjoint; no propagation or Ftrue residual paid',F_wick_count=len(F),F_gaussian_L2_upper=up(iv.sqrt(ir(g))),density_domination_upper=up(dom),F_actual_L2_upper=up(Fnorm),source_Hminus1_upper=up(S),rows=rows,coefficients=[[x.numerator,x.denominator]for x in c])

def toy():
 # independent dense self-adjoint contractions, including negative eigenvalues
 rng=np.random.default_rng(7789);checks=[]
 for rep in range(12):
  Q,_=np.linalg.qr(rng.normal(size=(7,7)));P,_=np.linalg.qr(rng.normal(size=(7,7)))
  A=(Q*np.linspace(-.97,.97,7))@Q.T;B=(P*np.linspace(-.92,.94,7))@P.T
  src=rng.normal(size=7);s0=src+.1*rng.normal(size=7);f=rng.normal(size=7);d=24
  c=np.array([float(x)for x in coeff()[:d+1]])
  def seq(M,u,kind=1):
   a=[u,kind*M@u]
   for i in range(1,d):a.append(2*M@a[-1]-a[-2])
   return np.array(a)
  driven=seq(B,s0);true=seq(A,src);TA=seq(A,f);UA=seq(A,f,2)
  e=[A@driven[0]-driven[1]]+[2*A@driven[i]-driven[i-1]-driven[i+1]for i in range(1,d)]
  direct=(c@true)@f
  rebuilt=(c@driven)@f+(src-s0)@(c@TA)+sum(e[i]@(c[i+1:]@UA[:d-i])for i in range(d))
  UB=seq(B,f,2)
  def row(U,k):return np.linalg.norm(U[k])
  # verify second-kind Duhamel using independent exact matrix polynomial recursion
  UAm=seq(A,np.eye(7),2);UBm=seq(B,np.eye(7),2)
  errs=[np.max(abs(UAm[j]-UBm[j]-sum(2*UAm[j-1-m]@(A-B)@UBm[m]for m in range(j))))for j in range(1,d+1)]
  checks.extend([abs(rebuilt-direct),max(errs)])
 assert max(checks)<1e-10
 return dict(dense_noncommuting_trials=12,max_abs_error=float(max(checks)))

def matrices(tr,lam,d):
 c=np.array([float(x)for x in coeff()[:d+1]])
 M,D,b=[tr[k]for k in ('h_M','h_D','h_b')]
 Kh=np.eye(len(b))-solve(M,D,assume_a='pos');bh=solve(M,b,assume_a='pos')
 U=np.zeros((d+1,len(b)));U[0]=bh;U[1]=Kh@bh
 for i in range(1,d):U[i+1]=2*Kh@U[i]-U[i-1]
 T=np.ones((d+1,len(lam)));T[1]=lam
 V=np.ones((d+1,len(lam)));V[1]=2*lam
 for i in range(1,d):
  T[i+1]=2*lam*T[i]-T[i-1];V[i+1]=2*lam*V[i]-V[i-1]
 W=np.stack([c@T]+[c[i+1:]@V[:d-i]for i in range(d)])
 # coefficients of the dual error (K-KG) U_m(KG) F followed by actual U_j(K);
 # source-delta term analogous Cheb recurrence.
 return c,U,W,T,V,Kh,bh

def audit(tr,ep,lam,d,root,lg=8):
 c,U,W,T,V,Kh,bh=matrices(tr,lam,d)
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.
 a0=np.zeros(8);errs=np.zeros((d+1,2));dv=np.zeros((d+1,2));dt=np.zeros((d+1,2));cross=np.zeros((d+1,d+1))
 refnorm=0.;trialnorm=0.
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,energy,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];h0=feat(x);F=ev(z,ep)
  uu=h0@U.T;ww=F@W.T;val=(uu@c)*F.sum(1)
  power=np.zeros(len(bh));hh=np.zeros_like(power)
  for j in range(60):
   hh=Kh@hh+bh
   if j+1 in (48,52,56,60):power+=hh/4
  fullval=(h0@power)*F.sum(1)
  R=[];P=[];N=[];J=[];Jgate=[]
  for k in (1,2):
   eta=realvec(zz[:,123*k:123*(k+1)]);pairs=[];correct=np.zeros_like(F);jj=np.zeros((len(x),2))
   for sg in (1.,-1.):
    y=m+sg*math.sqrt(2*h)*eta;yg=D0[None]*x+sg*np.sqrt(sig2)[None]*eta
    cc=cond(x,G,f,energy,y);alpha=cc[1];pairs.append(cc)
    fy=ev(y/np.sqrt(v)[None],ep);fg=ev(yg/np.sqrt(v)[None],ep);hy=feat(y)
    correct+=.5*(alpha[:,None]*(fy-F)-(fg-F))
    Gy,fy0,_,_=model(y)
    ty=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1);trv=.5*np.sum((fy0.conj()*(x-y+h*Gy)).real,axis=1)
    dU=(hy-h0)@U.T;dW=(fy-F)@W.T
    # e_s = s - u0; e0 = K u0-u1; ei=2K ui - u_{i-1}-u_{i+1}.
    q=.5*(ty-trv)*dW[:,0]-.5*dU[:,0]*dW[:,1]
    if d>1:q-=np.sum(dU[:,1:d]*dW[:,2:],axis=1)
    jj[:,0]+=.5*q;jj[:,1]+=.5*alpha*q
   cs=eval_cond(z,zm,Sinv,pairs);Kbase=cs[0][1].real;source=-.5*sum(b0 for yy,al,ind,d0,t,r,dJ,b0,ch in pairs)
   ku=Kbase@U.T
   R.append(np.column_stack((source-uu[:,0],ku[:,0]-uu[:,1],2*ku[:,1:d]-uu[:,:d-1]-uu[:,2:])))
   P.append(correct@T.T);N.append(correct@V.T);J.append(jj)
  # Exact algebraic static terms in signed residual.
  stt=-uu[:,0]*ww[:,0]+(uu[:,0]-uu[:,1])*ww[:,1]
  stt+=np.sum((2*uu[:,1:d]-uu[:,:d-1]-uu[:,2:])*ww[:,2:],axis=1)
  r1,r2=R;g1,g2=P;n1,n2=N;jj=.5*(J[0]+J[1])
  # accepted signed edge identity can be independently compared to conditional estimator
  a0+=w@np.column_stack((val,fullval,stt,jj[:,0],jj[:,1],np.sum(.5*(r1+r2)*ww,axis=1),F.sum(1)**2,((h0@(c@U-power))*F.sum(1))**2))
  for dest,A,B in ((errs,r1,r2),(dt,g1,g2),(dv,n1,n2)):
   dest[:,0]+=w@(.5*(A*A+B*B));dest[:,1]+=w@(A*B)
 e=np.sqrt(errs[:,0]/sw);t=np.sqrt(dt[:,0]/sw);vv=np.sqrt(dv[:,0]/sw)
 # Generic second-kind inequality. Uses diagnostic L2 estimates, so not certified.
 # delta source p(K)-p(KG) via T formula.
 pprice=0.
 for k in range(1,d+1):pprice+=c[k]*(k*t[0]+sum(2*(k-i)*t[i]for i in range(1,k)))
 # each R_i(K)-R_i(KG) from U_m Duhamel.
 uprice=[]
 for i in range(d):
  uprice.append(sum(c[k]*sum(2*(k-i-1-m)*vv[m]for m in range(k-i-1))for k in range(i+2,d+1)))
 data=a0/sw
 return dict(root=root,n=len(Z),degree=d,trial_cheb=float(data[0]),trial_full=float(data[1]),static_signed=float(data[2]),ungated_joint=float(data[3]),accepted_joint=float(data[4]),accepted_signed_total=float(data[2]+data[4]),conditional_signed_crosscheck=float(data[5]),F_L2_display=float(np.sqrt(data[6])),trial_difference_L2_display=float(np.sqrt(data[7])),generic_dual_price_display=float(e[0]*pprice+e[1:]@uprice),source_delta_L2_display=float(e[0]),source_recurrence_L2_display=e[1:].tolist())

if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz')
 data=rigorous(tr);data['toy_checks']=toy();print('strict',data['F_actual_L2_upper'],data['rows'],flush=True)
 (HERE/'MH_WEAK_B_PREP_CHEBYSHEV_BOUND.json').write_text(json.dumps(data,indent=2)+'\n')
 F=polynomial_F(tr,True);E,lam=grouped(F);ep=pack(E)
 rows=[]
 for r in (66901,66902):
  res=audit(tr,ep,lam,24,r);rows.append(res);print(res,flush=True)
  (HERE/'MH_WEAK_B_PREP_CHEBYSHEV_DIAGNOSTIC.json').write_text(json.dumps(dict(scope='algebraically exact Chebyshev trial; numerical static QMC residual diagnostics only, not proof',rows=rows),indent=2)+'\n')
