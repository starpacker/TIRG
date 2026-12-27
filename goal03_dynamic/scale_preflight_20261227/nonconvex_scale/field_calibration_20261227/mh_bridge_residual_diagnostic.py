"""Diagnostic on same deterministic actual R3 accepted fiber as prior.
Compares true conditional local bridge score to pinned OU Gaussian reference.
No accepted/rejected sampling; not a population or interval certificate."""
import numpy as np
from numpy.polynomial.legendre import leggauss
import mh_physical_bridge_diagnostic as m
nu=8251551286086683/36893488147419103232;h=.001;a=.954
precision=nu*(1+a*a)/(2*h);refmean=a*(m.a[1:]+m.b[1:])/(1+a*a)/np.sqrt(nu)
def run(n,width):
    pts,w=leggauss(n);mid=(m.a[1:]+m.b[1:])/2
    grid=np.array(np.meshgrid(mid[0]+width*pts,mid[1]+width*pts,indexing='ij')).reshape(2,-1).T
    W=np.outer(w,w).ravel()*width**2
    X=np.column_stack([np.full(len(grid),m.th),grid])
    logw=m.logk(m.a,X)+m.logk(X,m.b);q=np.exp(logw-logw.max())*W;norm=q.sum();q/=norm
    z=grid/np.sqrt(nu)
    score=np.sqrt(nu)*(m.ky(m.a,X)+m.kx(X,m.b))[:,1:]
    r=score+precision*(z-refmean)
    e=np.sum(q*np.sum(r*r,axis=1))
    gain=(1/precision-1/(precision+1))/2*e
    # Numerical diagnostic for conditional prior KL; integrals are over wide but finite square.
    logdensity=logw-logw.max()-np.log(norm)+np.log(nu)
    logG=np.log(precision/(2*np.pi))-.5*precision*np.sum((z-refmean)**2,axis=1)
    prior=np.sum(q*(logdensity-logG))
    print(n,width,'precision',precision,'resid_white_L2sq',e,'readout_KL_proxy_upper_if_moments_exact',gain,'prior_KL_quadrature',prior,'mean residual',q@r)
for n,width in [(170,.32),(240,.36)]:run(n,width)
