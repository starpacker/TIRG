"""Conditional signed gate covariance: zero Gaussian mean and Lipschitz contraction."""
from mh_weak_B_gate_hermite_line import *
from numpy.polynomial.hermite_e import poly2herme
from scipy.special import factorial
def envelope(c,w,k):
 # P= -k(w0 H1+w1 H2+w2 H3). Gaussian covariance of P and beta(ell).
 # Exact for exact coefficients, float only here. For any 1-Lipschitz beta,
 # Var beta(ell) <= Var ell, and <=1/4 since beta in [0,1].
 cc=poly2herme(c)
 vell=np.sum(factorial(np.arange(1,len(cc)))*cc[1:]**2)
 vp=k*k*np.dot(w*w,[1,2,6])
 # Odd part uses only odd ell, antithetic comparison. Even component alone
 # can use full centered Lipschitz variance, orthogonality permits l2 balance.
 vodd=np.sum(factorial(np.arange(1,len(cc),2))*cc[1::2]**2)
 vodd=min(vodd,.25);vv=min(vell,.25)
 vo=k*k*(w[0]**2+6*w[2]**2);ve=k*k*2*w[1]**2
 # optimize split of variance budget, odd <= vodd.
 if vp==0:return 0.,0.,0.,0.
 t=min(vodd,vv*vo/vp)
 ab=math.sqrt(vo*t)+math.sqrt(ve*max(0.,vv-t))
 # Direct derivative contraction equivalent to Hermite P=(-d/dz+z)W;
 # abs signed integral <= ||W * ell'||_1, with alpha<=1.
 # Polynomial coefficients in Hermite basis; product expectation via Cauchy.
 de=poly2herme(polyder(c));vd=np.sum(factorial(np.arange(len(de)))*de**2)
 derivb=k*math.sqrt(np.dot(w*w,[1,1,2])*vd)
 return math.sqrt(vp*vv), ab, derivb, math.sqrt(vell)
def run(root,lg):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));rows=[];weights=[]
 for z in Z:
  x=realvec(z[:123])/np.sqrt(Q+.7);Gx,f,U=model(x);nf=np.sqrt(dot(f,f));e0=f/nf;sig=math.sqrt(2*h)
  z0=realvec(z[123:]);w0=z0-dot(e0,z0)*e0;y0=x-h*Gx+sig*w0
  c=gate_poly(x,y0,sig*e0,Gx,U);w=Wcoeff(x,y0,sig*e0)
  # source importance weight, same original model and frozen reference
  weight=np.exp(-U+.5*dot(x,(Q+.7)*x))
  rows.append(envelope(c,w,nf/sig));weights.append(weight)
 a=np.array(rows);weights=np.asarray(weights);v=a*weights[:,None]/weights.mean()
 print(root, 'mean',v.mean(0),'sd',v.std(0),'q99',np.quantile(v,.99,axis=0),'max',v.max(0),flush=True)
 return dict(root=root,n=len(a),mean=v.mean(0).tolist(),sd=v.std(0).tolist(),q99=np.quantile(v,.99,axis=0).tolist(),max=v.max(0).tolist())
if __name__=='__main__':
 out=dict(scope='actual Fourier integrand, analytic pointwise envelope identities evaluated with ordinary mathematical QMC; no certified population or new acquisitions',rows=[run(root,10) for root in (60251,60252)])
 (HERE/'MH_WEAK_B_GATE_VARIANCE_ENVELOPE.json').write_text(json.dumps(out,indent=2)+'\n')
