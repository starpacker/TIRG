"""Independent exact-score transfer checks in 1D Gaussian latent examples.
Physical camera coefficient theorem is general; these are not actual TIRG data."""
import numpy as np,json
from pathlib import Path
from scipy.special import roots_hermitenorm
z,w=roots_hermitenorm(512);w/=np.sqrt(2*np.pi);X=z[:,None];Z=z[None,:];W=w[:,None]*w[None,:]
tests=[lambda c:c*c,lambda c:np.cos(.5*c),lambda c:np.sin(.75*c)]
rows=[]
for sigma in [.3,.1,.02]:
    for nonlinear in [False,True]:
        F=X+X**3/3 if nonlinear else X
        C=F+sigma*Z;S=.5*(X/sigma)**2*(Z*Z-1)
        if nonlinear:
            dv=1-2/(1+X*X)**2;dvdir=8*X*X/(1+X*X)**4;dw=(X**4+4*X*X-1)/(1+X*X)**3
            T=.5*(dv*dv-dvdir-dw)
        else:T=.5*(X**4-5*X*X+2)
        lhs=np.array([np.sum(W*S*test(C))for test in tests]);rhs=np.array([np.sum(W*T*test(C))for test in tests])
        err=np.max(abs(lhs-rhs)); print("audit",sigma,nonlinear,err,lhs,rhs); assert err<2e-6
        rs=np.sum(W*S*S);ts=np.sum(W*T*T)
        rows.append(dict(sigma=sigma,nonlinear=nonlinear,conditional_test_max_residual=float(err),raw_second=float(rs),latent_second=float(ts),gain=float(rs/ts)))
out=dict(scope='independent Gaussian quadrature on linear/nonlinear observation F, polynomial contrast response j=x; conditional identity calibration only',rows=rows)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
