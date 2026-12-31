"""Deterministic Gibbs quadrature (not a physical trajectory).
Two-site interacting O(2) model; illustrative parameter set, NOT frozen Phase04.
H = r/2*(|a|²+|b|²) + u/4*(|a|⁴+|b|⁴) + k/2*|a-b|².
"""
import numpy as np, json
r,u,k,T,g,sigma,n=1.,1.,.5,1.,.2,.4,5
def run(dx):
    x=np.arange(-5,5+dx/2,dx); y=np.arange(-6,6+dx/2,dx)
    X,Y=np.meshgrid(x,x,indexing='ij'); Q=X*X+Y*Y
    f=np.exp(-((r+k)*Q/2+u*Q**2/4)/T)
    E=np.exp(k*x[:,None]*x[None,:]/T)
    m=f*(E@f@E.T); norm=m.sum(); m/=norm
    # derivative H for measured site, retain hidden-site coupling by quadrature
    HX=(r+k)*X+u*Q*X; HY=(r+k)*Y+u*Q*Y
    dX=m*HX-k*f*(E@(X*f)@E.T)/norm
    dY=m*HY-k*f*(E@(Y*f)@E.T)/norm
    jU=-g*dY; jV=g*dX
    s2=(m*X*X).sum(); kappa=(m*X**4).sum()/s2**2
    noise=sigma/np.sqrt(n)
    def kernels(gain):
        z=y[:,None]-gain*x[None,:]
        G=np.exp(-z*z/(2*noise**2))/(np.sqrt(2*np.pi)*noise)
        return G,-z/noise**2*G
    G1,D1=kernels(1.)
    rows=[]
    for lam in [.01,.02,.04,.08,.125,.25,.5,1.]:
        G2,D2=kernels(lam)
        p=G1@m@G2.T
        dp1=D1@m@G2.T;dp2=G1@m@D2.T
        v1=G1@jU@G2.T;v2=lam*G1@jV@G2.T
        # direct conditional current vs Gibbs IBP + noisy static Fisher
        # compare integrated weighted squared discrepancy
        mask=p>1e-200
        sq=lambda z: (z[mask]**2/p[mask]).sum()*dx**2
        lead=20*(sq(v1)+sq(v2))/sigma**2
        fish=20*(g*T*lam)**2*(sq(dp1)+sq(dp2))/sigma**2
        err=(sq(v1-g*T*lam*dp2)+sq(v2+g*T*lam*dp1))**.5
        low=20*(g*T*lam)**2*(1/(sigma**2*(lam**2*s2+noise**2))+1/(sigma**2*(s2+noise**2)))
        high=200*(g*T*lam)**2/sigma**4
        rows.append(dict(lam=lam,mean_signal_sq=float(s2),normalized_mass=float(p.sum()*dx**2),direct_current_kl_h2=float(lead),fisher_kl_h2=float(fish),relative_difference=float(abs(lead-fish)/fish),current_identity_l2_error=float(err),lower=float(low),upper=float(high),lambda_rescaled=float(lead/lam**2)))
    return dict(step=dx,one_site_kurtosis=float(kappa),even_current_integrated_odd_residual=float(np.abs(jU.sum(axis=1)).sum()),rows=rows)
if __name__=='__main__':
    a,b=run(.1),run(.05)
    for z in (a,b):
        for row in z['rows']:
            assert row['lower']<row['direct_current_kl_h2']<row['upper']
            assert row['relative_difference']<1e-7
            assert abs(row['normalized_mass']-1)<1e-8
    print(json.dumps(dict(scope='deterministic illustrative two-site interacting Gibbs quadrature; no new physical evolution; not Phase04 confirmation',coarse=a,fine=b),indent=2))
