"""Actual original MH force cubic potential and finite-step edge cohomology.
Rational Gaussian moment accounting and deterministic Fourier fixture only.
"""
from mh_augmented_direction_covariance import *
from fractions import Fraction as F
S={tuple(w):i for i,w in enumerate(W)}
pairs=[(i,j,S[tuple(p+q)]) for i,p in enumerate(W) for j,q in enumerate(W) if tuple(p+q) in S]
def cf(i,j):return F(-9*int(W[i]@W[j]),50)
def make(a):
  rr=[];cc=[];vv=[1/(F(int(q))+a) for q in Q];mean=F(0);mf=F(0);var=F(0);res=F(0);grad=F(0);cross=F(0)
  for i,j,k in pairs:
    l=len(W)-1-k;qs=[F(int(Q[z]))+a for z in (i,j,l)]
    c=(qs[0]*cf(j,l)+qs[1]*cf(i,l)+qs[2]*cf(i,j))/sum(qs)
    d=cf(i,j)-c;cc.append(c);rr.append(d)
    w=2*vv[i]*vv[j];var+=w*cf(i,j)**2;res+=w*d*d;grad+=w*c*c;cross+=w*c*d
    if k==61:mean+=d*vv[i];mf+=cf(i,j)*vv[i]
  assert cross==0 and var==res+grad
  return cc,rr,mean,mf,var,res,grad
ij=np.array(pairs);i,j,k=ij.T
def run():
  panels=[]
  for a in (F(0),F(7,10),F(1),F(2)):
    cc,rr,m,mf,var,res,grad=make(a)
    panels.append(dict(a=float(a),force_mean=float(mf),linear_correction=float(m),mean_square_force=float(mf*mf+var),mean_square_nongradient=float(res),fraction=float(res/(mf*mf+var)),gaussian_orthogonality_exact=True))
  a=F(7,10);cc,rr,m,mf,var,res,grad=make(a);C=np.array(list(map(float,cc)));R=np.array(list(map(float,rr)));m=float(m)
  def vec(x,c,z):
    r=np.zeros(len(W),complex);np.add.at(r,k,c*x[i]*x[j]);r[61]+=z;return r
  def chi(x):return dot(x,vec(x,C,0))/3+m*x[61].real
  def gauge(x):
    G,f,_=model(x);return chi(x)-h/2*dot(f,G)
  fixtures=[]
  for scale in (1.,3.,6.):
    x=state(scale,.15);y=state(scale*1.07,.24);d=y-x
    G,f,U=model(x);H,g,V=model(y);tf,sf,*_=edge(x,y);tr,sr,*_=edge(y,x)
    D=vec(x,R,-m);E=vec(y,R,-m);cv=vec(x,C,m)
    eta=1e-5;gd=(chi(x+eta*d)-chi(x-eta*d))/(2*eta)
    # Cubic trapezoid error is chi_cubic(d)/2; linear term cancels.
    rem=.5*dot(D+E,d)+dot(d,vec(d,C,0))/6
    err=abs(tf-tr-(gauge(y)-gauge(x))-rem)
    # finite signed physical accepted edge ratio between active kernels incl passive Gibbs
    eps=.73
    logr=-U+logq(x-h*G+h*eps*f,y)+min(0.,loggate(x,y))-(-V+logq(y-h*H+h*eps*g,x)+min(0.,loggate(y,x)))
    vx=eps*gauge(x)+eps**2*sf/2;vy=eps*gauge(y)+eps**2*sr/2
    assert abs(logr-(vy-vx+eps*rem))<1e-12
    assert abs(gd-dot(cv,d))<1e-10 and np.max(abs(f-cv-D))<1e-12 and err<1e-12
    fixtures.append(dict(scale=scale,coboundary_error=err,finite_signed_flux_error=abs(logr-(vy-vx+eps*rem)),force_decomposition_error=float(np.max(abs(f-cv-D))),gradient_dir_error=abs(gd-dot(cv,d)),raw_edge=tf-tr,residual_edge=rem))
  out=dict(scope='exact Gaussian rational weighted projection and original discrete MH deterministic algebra only, not a physical KL or new acquisition',panels=panels,fixtures=fixtures)
  (HERE/'MH_PREPARATION_EDGE_HODGE_CHECK.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
