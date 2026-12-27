"""Synthetic Gaussian conditional identity Xi=Cov(logrho/nu,score)-grad KL.
No physical samples, no actual active conditional-law estimate.
"""
import numpy as np,json
from pathlib import Path
def run():
 rng=np.random.default_rng(202612271030);rows=[]
 # scalar hidden conditional y, two camera coords, nonlinear means & varying variances.
 x=np.array([.31,-.47]);n=300000
 def pars(x):
  a=.3*x[0]+.7*x[1]+.2*x[0]*x[1];b=-.4*x[0]+.1*x[1]*x[1]
  va=np.exp(.3*x[0]-.2*x[1]);vb=np.exp(-.1*x[0]+.4*x[1])
  da=np.array([.3+.2*x[1],.7+.2*x[0]]);db=np.array([-.4,.2*x[1]])
  dla=np.array([.3,-.2]);dlb=np.array([-.1,.4])
  return a,b,va,vb,da,db,dla,dlb
 def KL(x):
  a,b,va,vb,*_=pars(x);return .5*(np.log(vb/va)+(va+(a-b)**2)/vb-1)
 a,b,va,vb,da,db,dla,dlb=pars(x);d=a-b;y=a+np.sqrt(va)*rng.normal(size=n)
 h=.5*(np.log(vb/va)+(y-b)**2/vb-(y-a)**2/va)
 t=(y-a)[:,None]*da/va + .5*((y-a)**2/va-1)[:,None]*dla
 # closed-form exact conditional score covariance:
 # h centered quadratic coeff (1/vb-1/va)/2, linear coeff d/vb.
 cov=va*dla*.5*(1/vb-1/va)+da*d/vb
 Xi=d*db/vb+.5*((va+d*d)/vb-1)*dlb
 eps=1e-5;grad=np.array([(KL(x+eps*e)-KL(x-eps*e))/(2*eps)for e in np.eye(2)])
 exacterr=np.max(abs(cov-grad-Xi));assert exacterr<1e-8
 mc=((h-h.mean())[:,None]*t).mean(0);se=((h-h.mean())[:,None]*t).std(0,ddof=1)/np.sqrt(n)
 z=(mc-cov)/se;assert np.max(abs(z))<5
 # conditional Fisher and log ratio variance block Cauchy.
 F=np.outer(da,da)/va+.5*np.outer(dla,dla)
 varh=va*d*d/vb**2+.5*va*va*(1/vb-1/va)**2
 # two-dimensional real test direction exact
 for p in np.eye(2):assert (p@cov)**2<=varh*(p@F@p)+1e-12
 out=dict(scope='synthetic conditional Gaussian with x-dependent means and variances; exact covariance-gradient identity, no physical',seed=202612271030,n=n,Xi=Xi.tolist(),cov=cov.tolist(),KL_grad=grad.tolist(),max_error=float(exacterr),MC_z=z.tolist(),hidden_logratio_variance=float(varh),conditional_Fisher=F.tolist())
 Path('active_conditional_entropy_leakage_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
