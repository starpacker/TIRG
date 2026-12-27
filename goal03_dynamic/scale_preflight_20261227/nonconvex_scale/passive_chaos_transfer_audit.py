"""Independent finite-dimensional replay of Gaussian tilt and chaos norm transform."""
from passive_polynomial_tilt_screen import covariance
from passive_chaos_transfer_screen import chmat
from passive_path_density_bound import *
from numpy.polynomial.hermite_e import hermegauss,hermeval2d
def run():
    here=Path(__file__).resolve().parent;z=json.loads((here/'certify_passive_chaos_transfer.json').read_text())['rows'];details=[]
    for row in z:
       m=float(F(row['m']));T=float(F(row['T']));sH=float(F(row['sH']));sW=float(F(row['sW']));d=row['degree'];s,b,c=coeff(m,1,sH,sW,T)
       ts=np.linspace(0,T,9);mx=0;H2=0.;err=0
       for qi,bi,n in zip(Ks+m,b,counts):
           G=np.exp(-qi*abs(ts[:,None]-ts[None,:]))/qi;C=covariance(qi,bi,s,T,ts);L=np.linalg.cholesky(G);R=np.linalg.solve(L,np.linalg.solve(L,C).T).T;R=(R+R.T)/2
           mx=max(mx,np.linalg.eigvalsh(R)[-1]);H2+=n*np.linalg.norm(R-np.eye(len(ts)),'fro')**2
           # Fine grid independent approximate quadratic covariance replay at every 32nd node.
           tf=np.linspace(0,T,257);Gf=np.exp(-qi*abs(tf[:,None]-tf[None,:]))/qi;w=np.ones(257)*T/256;w[[0,-1]]/=2;w*=bi;w[[0,-1]]+=s;lf=np.linalg.cholesky(Gf);Q=np.eye(257)-2*(lf.T*w)@lf;Ct=lf@np.linalg.solve(Q,lf.T);C0=Ct[::32,::32]
           err=max(err,float(np.max(abs(C0-C))))
       details.append(dict(m=m,T=T,degree=d,relative_max=mx,relative_cov_HS=float(np.sqrt(H2)),certified_rho=row['rho_upper'],certified_HS=row['cov_shift_HS_upper'],fine_grid_cov_max_difference=err))
       assert mx<row['rho_upper']+1e-8 and np.sqrt(H2)<row['cov_shift_HS_upper']+1e-8
    # Independent two-dimensional polynomial transfer with exact-degree Gaussian quadrature.
    rng=np.random.default_rng(202612270661);d=12;X,w=hermegauss(16);X0,X1=np.meshgrid(X,X,indexing='ij');W=w[:,None]*w[None,:]/(2*np.pi)
    R=np.array([[1.05,.03],[.03,.96]]);A=np.linalg.cholesky(R);Y0=A[0,0]*X0;Y1=A[1,0]*X0+A[1,1]*X1
    rho=np.linalg.eigvalsh(R)[-1];D=np.linalg.norm(R-np.eye(2));B=chmat(d,rho,D)
    ratios=[]
    for j in range(20):
       C=rng.normal(size=(d+1,d+1));C[np.add.outer(np.arange(d+1),np.arange(d+1))>d]=0
       # stabilize large factorial contribution
       from math import factorial
       C/=np.sqrt(np.array([factorial(i) for i in range(d+1)])[:,None]*np.array([factorial(i)for i in range(d+1)])[None,:])
       a=hermeval2d(X0,X1,C);b=hermeval2d(Y0,Y1,C);ratios.append(float(np.sqrt(np.sum(W*b*b)/np.sum(W*a*a))))
    upper=float(np.linalg.svd(B,compute_uv=False)[0]);assert max(ratios)<upper
    out=dict(scope='independent finite grid covariance and two-dimensional polynomial numerical check, strict constants separately audited',rows=details,polynomial_max_ratio=max(ratios),polynomial_bound=upper)
    (here/'passive_chaos_transfer_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
