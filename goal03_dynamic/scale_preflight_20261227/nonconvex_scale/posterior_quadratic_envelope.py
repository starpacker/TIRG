"""Conditional tilted Gaussian path proposal for *actual* original passive camera posterior.
Analytic continuous covariance, floating feasibility parameters only."""
from passive_camera_density_jensen import *
from scipy.optimize import differential_evolution
from scipy.linalg import expm,eigh
from math import cosh,sinh,cos,sin,sqrt
T=.016;frames=np.arange(5)*.004
def covariance(q,b,s):
    k2=q*q-4*b;r=q-4*s
    def u(t):
        if abs(k2)<1e-12:return 1+r*t,r
        k=sqrt(abs(k2))
        if k2>0:return cosh(k*t)+r*sinh(k*t)/k,k*sinh(k*t)+r*cosh(k*t)
        return cos(k*t)+r*sin(k*t)/k,-k*sin(k*t)+r*cos(k*t)
    a,d=u(T);W=d+r*a
    assert W>0
    out=np.array([[2*u(min(t1,t2))[0]*u(T-max(t1,t2))[0]/W for t2 in frames]for t1 in frames])
    return out
def envelope(m,sH,sW):
    J=Jensen(m);a=m-1;V=sum(1/J.q)
    aH=a/2-sH/12;cH=sH*sH/24;s=aH/2
    w0=-a*N/2;cW=sW*sW/12+sW**3/72
    b=N/4+a*(m+1+2*K)/4-sW/6-sW*sW/48
    const=cH+T*(w0+cW);logM=const
    for qi,n in zip(*np.unique(J.q,return_counts=True)):
        bi=b[np.flatnonzero(J.q==qi)[0]]
        x,y=expm(T*np.array([[0.,-4.],[bi,-2*qi]]))@np.array([1.,s])
        den=x*(1-2*s/qi)-2*y/qi
        if den<=0 or x<=0:raise ValueError('nonfinite')
        logM-=.5*n*np.log(den)
    St=np.array([covariance(J.q[i],b[i],s)+noises[k]*np.eye(5)for k,i in enumerate(camera)])
    if np.any(np.linalg.eigvalsh(St)<=0):raise ValueError('not positive')
    R=np.linalg.inv(St)
    D=J.Sin-R
    eigen=[float(eigh(D[k],J.Sin[k],eigvals_only=True)[-1])for k in range(3)]
    offset=logM+sum(np.linalg.slogdet(J.S[k])[1]-np.linalg.slogdet(St[k])[1]for k in range(3))
    return offset,np.array(eigen),logM,St
def opt(m,E):
    def obj(x):
        try:
            o,e,l,_=envelope(m,*x);return o+E*max(0,max(e))
        except (ValueError,AssertionError,OverflowError):return 1e5
    z=differential_evolution(obj,[(0,20),(0,30)],seed=645,popsize=6,maxiter=30,tol=1e-6)
    sH,sW=np.round(z.x,4);a,e,l,St=envelope(m,sH,sW)
    return dict(m=m,E=E,sH=sH,sW=sW,log_unconditional_mgf=l,log_conditional_mgf_upper=a+E*max(0,max(e)),offset=a,max_eigen=e.tolist(),covariance_tilted=St.tolist())
if __name__=='__main__':
    # Jensen() initialization includes unnecessary grid optimization, cache it.
    _old=Jensen
    from functools import lru_cache
    Jensen=lru_cache(None)(_old)
    # remove repeated 123 expm for equal q by script implementation below
    rows=[]
    for E in [0,15,20,30,40,60]:
        row=opt(2.974,E);print({k:v for k,v in row.items()if k!='covariance_tilted'},flush=True);rows.append(row)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(scope='floating conditional continuous tilted OU quadratic envelope; no population certificate until rational covariance audit',rows=rows),indent=2)+'\n')
