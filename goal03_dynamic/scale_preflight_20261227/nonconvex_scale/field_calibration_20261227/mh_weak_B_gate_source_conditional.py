"""Source-only envelope for actual frozen one-edge B gate derivative.
Gaussian proposal norm of the actual gate gradient, exact chaos contractions
for local terms and separated bilocal quintic remainder. Numerical diagnostics
only in this implementation; no physical acquisition or population certificate.
"""
import math,json
from pathlib import Path
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri
from mh_weak_B_gate_hermite_line import *
from mh_augmented_direction_covariance import field,proj,dot,cells,n,N,W,K,Q,h
sig=math.sqrt(2*h);vv=2*h*len(Q);cq=2*h*sum(Q)
# Gaussian field covariance on the original exact collocation grid.
C00=field(np.ones(len(Q),complex)*2*h)
C01=field(Q.astype(complex)*2*h)
C11=field(Q.astype(complex)**2*2*h)
# coefficients are normalized FFT. Covariance convolution eigenvalues.
def eig(C):return (np.fft.fftn(C)/N).real
def convform(a,b,kernel):
 return float(np.sum((np.fft.fftn(a)/N).conj()*(np.fft.fftn(b)/N)*kernel).real)
kern=[]
for j in (1,2,3):
 aa=eig(math.factorial(j)*C00**j)
 ab=eig(math.factorial(j)*C00**(j-1)*C01)
 bb=eig(math.factorial(j-1)*(C00**(j-1)*C11 + ((j-1)*C00**(j-2)*C01**2 if j>1 else 0)))
 kern.append((aa,ab,bb))
# variance of projection Pi(a * :eta^j:) as sum over all retained Fourier modes
projkern={j:eig(math.factorial(j)*C00**(j+1)/(2*h)) for j in (1,2,3)}
def projchaosnorm(a,j):
 return math.sqrt(max(0.,convform(a,a,projkern[j])))
def local_norm(a0,aa,bb):
 m=float(np.mean(a0));parts=[m*m]
 for j,(a,b,(k1,k2,k3)) in enumerate(zip(aa,bb,kern),1):
  val=convform(a,a,k1)+2*convform(a,b,k2)+convform(b,b,k3)
  assert val>=-1e-10*max(1.,parts[0]),(j,val)
  parts.append(max(0.,val))
 return math.sqrt(sum(parts)),parts
# real frame restricted to coordinates appearing in triad orbit.
Bmat=np.stack([realvec(v) for v in np.eye(123)],axis=1)
vis=np.flatnonzero(np.any(abs(Bmat[np.unique(triidx.reshape(-1))])>0,axis=0))
Bvis=Bmat[:,vis]
def Wsource(x,m,f):
 xx=x[triidx];mm=m[triidx];a=0.;b=np.zeros(len(vis));V=np.zeros((len(vis),len(vis)))
 for l in range(3):
  p=(l+1)%3;q=(l+2)%3
  wp=C[l]/len(triidx)
  p0=Bvis[triidx[:,p]];q0=Bvis[triidx[:,q]];r0=Bvis[triidx[:,l]]
  xp,xq,xr=xx[:,p],xx[:,q],xx[:,l]
  mp,mq,mr=mm[:,p],mm[:,q],mm[:,l]
  a+=wp*np.sum((xp*xq*mr-xr*mp*mq).real)
  b+=wp*sig*np.sum((xp[:,None]*xq[:,None]*r0-xr[:,None]*(mp[:,None]*q0+mq[:,None]*p0)).real,axis=0)
  T=np.einsum('i,ij,ik->jk',xr,p0,q0).real
  V-=wp*sig**2*(T+T.T)/2
 a+=np.trace(V)
 ef=coords(f)[vis]/math.sqrt(dot(f,f))
 W2=a*a+np.dot(b,b)+2*np.sum(V*V)
 P2=W2+float(b@ef)**2+4*float(np.dot(V@ef,V@ef))
 return W2,P2,(a,b,V)
def derivative(x,m,f):
 # f·grad_y ell = <f, y^3/6-x y^2/4+x^3/12>
 # −h/2 [<Q²f,y> + <Qf,y³>/6 + <f y²,Qy>/2
 #             + <Pi(f y²),Pi(y³)>/12]
 X=field(x);M=field(m);F=field(f);QF=field(Q*f);QQF=field(Q*Q*f);QM=field(Q*m)
 # Split bilocal quintic into means, one-factor fluctuation (local), and residual.
 A0=proj(F*(M*M+vv));B0=proj(M**3+3*vv*M)
 AF=field(A0);BF=field(B0)
 p3=F/6-h*QF/12-h*AF/24
 p2=-F*X/4-h*F*BF/24
 p1=-h*QQF/2
 p0=F*X**3/12+h*dot(A0,B0)/24
 t=-h*F/4
 # y² Qy: (M²+2M eta+eta²)(QM+zeta)
 # constant part incl contractions; other terms in Wick basis.
 a0=p0+p1*M+p2*(M*M+vv)+p3*(M**3+3*vv*M)+t*((M*M+vv)*QM+2*M*cq)
 a1=p1+2*M*p2+3*(M*M+vv)*p3+t*(2*M*QM+2*cq)
 b1=t*(M*M+vv)
 a2=p2+3*M*p3+t*QM
 b2=t*2*M
 a3=p3;b3=t
 local,parts=local_norm(a0,[a1,a2,a3],[b1,b2,b3])
 # A'=Pi(2 F M eta+ F :eta²:), B'=Pi(3(M²+vv)eta+3M:eta²:+:eta³:)
 aa=[projchaosnorm(2*F*M,1),projchaosnorm(F,2)]
 bb=[projchaosnorm(3*(M*M+vv),1),projchaosnorm(3*M,2),projchaosnorm(np.ones_like(M),3)]
 A4=sum(3**((j+1)/2)*u for j,u in enumerate(aa));B4=sum(3**((j+1)/2)*u for j,u in enumerate(bb))
 rem=h*A4*B4/24
 return local+rem,local,rem,parts, (a0,[a1,a2,a3],[b1,b2,b3],A0,B0)
def direct_gradient(x,y,f):
 X=field(x);Y=field(y);FF=field(f);G=Q*y+proj(Y**3)/6;Hf=Q*f+proj(Y**2*FF)/2
 return float(np.mean(FF*(Y**3/6-X*Y**2/4+X**3/12)))-h*dot(Hf,G)/2
def check(x):
 G,f,_=model(x);m=x-h*G;W2,P2,aux=Wsource(x,m,f);P,L,R,parts,localaux=derivative(x,m,f)
 a,b,V=aux
 a0,aa,bb,A0,B0=localaux;M=field(m);F=field(f)
 rng=np.random.default_rng(571)
 err=[];ww=[];pp=[];rr=[]
 for z in rng.standard_normal((128,123)):
  u=realvec(z);y=m+sig*u;E=field(sig*u);Z=field(sig*Q*u)
  ww.append(a+b@z[vis]+z[vis]@V@z[vis]-np.trace(V))
  actual=Wcoeff(x,y,np.zeros_like(y))[0]
  assert abs(ww[-1]-actual)<1e-12
  val=np.mean(a0+aa[0]*E+bb[0]*Z+aa[1]*(E*E-vv)+bb[1]*(E*Z-cq)+aa[2]*(E**3-3*vv*E)+bb[2]*(E*E*Z-vv*Z-2*cq*E))
  ar=proj(F*field(y)**2)-A0;br=proj(field(y)**3)-B0
  rest=-h*dot(ar,br)/24
  pp.append(val);rr.append(rest);err.append(abs(val+rest-direct_gradient(x,y,f)))
 assert max(err)<2e-11,max(err)
 return dict(max_poly_identity_error=max(err),exact_W2=W2,W2_numeric=float(np.mean(np.array(ww)**2)),exact_local_norm=L,local_norm_numeric=float(np.sqrt(np.mean(np.array(pp)**2))),bilocal_rem_bound=R,rem_numeric=float(np.sqrt(np.mean(np.array(rr)**2))),P2=P2,local_chaos_squared=parts,source_envelope=math.sqrt(P2)*P)
def run(root,lg):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));rows=[];weights=[]
 for z in Z:
  x=realvec(z)/np.sqrt(Q+.7);G,f,U=model(x);m=x-h*G
  W2,P2,_=Wsource(x,m,f);P,L,R,_,_=derivative(x,m,f)
  weight=np.exp(-U+.5*dot(x,(Q+.7)*x));weights.append(weight)
  rows.append([math.sqrt(P2)*P,math.sqrt(P2)*L,math.sqrt(P2)*R,math.sqrt(W2),P])
 a=np.array(rows);w=np.asarray(weights);v=a*w[:,None]/w.mean()
 row=dict(root=root,n=len(a),mean=v.mean(0).tolist(),std=v.std(0).tolist(),q99=np.quantile(v,.99,axis=0).tolist(),max=v.max(0).tolist(),mean_weights=float(w.mean()))
 print(row,flush=True);return row
if __name__=='__main__':
 from mh_augmented_direction_covariance import state
 checks=[check(state(k,.27)) for k in (1,3,6)]
 print('checks',checks,flush=True)
 out=dict(scope='mathematical source-only conditional Gaussian bound; pointwise algebra exact, IEEE evaluation and QMC diagnostics only',checks=checks,rows=[run(root,10) for root in (62051,62052)])
 (HERE/'MH_WEAK_B_GATE_SOURCE_CONDITIONAL.json').write_text(json.dumps(out,indent=2)+'\n')
