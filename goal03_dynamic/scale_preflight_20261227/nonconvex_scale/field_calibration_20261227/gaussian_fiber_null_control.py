"""Exact conditional-null controls on observation fiber, synthetic audit only.
No physical data or simulation. Real detector covariance.
"""
import numpy as np,json
from pathlib import Path
def audit():
    rng=np.random.default_rng(202612270991);n=400000
    z=rng.normal(size=n);eta=.5*rng.normal(size=n);X=z+.1*z*z;J=1+.2*z;J2=.2;Y=X+eta
    C=z-4*eta*J;DC=1+4*J*J-4*eta*J2;Q=C*C-DC
    f=np.tanh(Y);a=np.sin(Y);g=np.stack([a*f*C,a*f*Q],axis=-1)
    zn=g.mean(0)/(g.std(0,ddof=1)/np.sqrt(n));assert np.max(abs(zn))<5
    M=np.array([[1.,.3,-.2],[.1,.8,.5],[.4,-.1,1.2]])
    v=np.array([.8,-.2,.3]);W=np.array([.1,.25,-.15]);rows=[]
    for sigma in [1.,.01,.0001,1e-6]:
        S=sigma*np.eye(3);Si=np.linalg.inv(S);Qi=np.linalg.inv(M@M.T+S)
        Z=rng.normal(size=(20000,3));eta=rng.normal(size=(20000,3))*np.sqrt(sigma);Y=Z@M.T+eta
        C=Z-eta@Si@M;G=np.eye(3)+M.T@Si@M
        u=M.T@Qi@v;a=M.T@Qi@W;s=Y@Qi@v;sw=Y@Qi@W
        L=eta@Si@v;raw1=L;raw2=eta@Si@W+.5*(L*L-v@Si@v)
        cu=C@u;qu=cu*cu-u@G@u
        corrected1=raw1+cu
        corrected2=raw2+C@a+s*cu-.5*qu
        target2=sw+.5*(s*s-v@Qi@v)
        err=[np.max(abs(corrected1-s)),np.max(abs(corrected2-target2))]
        assert max(err)<2e-8
        rows.append(dict(detector_variance=sigma,max_error=list(map(float,err))))
    out=dict(scope='artificial nonlinear scalar latent and linear multivariate Gaussian; no actual trajectory or fit',seed=202612270991,nonlinear_conditional_null_moment_z=zn.tolist(),linear_exact=rows)
    Path('gaussian_fiber_null_control_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
