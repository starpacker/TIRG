"""True stationary moment domination retaining uniform-mode quartic-tail damping.
Gaussian-weight numerical preflight; certify quadrature and arithmetic before use."""
from quartic_joint_dual_gaussian_norm import *
from scipy.special import eval_hermitenorm
from scipy.integrate import quad
def run4(mass=1.75):
    T,index,A,L=run3(mass)
    t=time.time();groups={};ix=[[]for _ in range(8)];rr=[[]for _ in range(8)]
    for (rank,code),i in index.items():
        w=[]
        for _ in range(rank):code,k=divmod(code,N);w.append(k)
        n=w.count(i0);word=tuple(k for k in w if k!=i0)
        if word not in groups:groups[word]=len(groups)
        ix[n].append(i);rr[n].append(groups[word])
    P=[]
    for n in range(8):
        R=csr_matrix((np.ones(len(ix[n])),(rr[n],np.arange(len(ix[n])))),shape=(len(groups),len(ix[n])))@T[ix[n]]
        P.append(R)
    D=np.zeros((8,8));quad_error=np.zeros_like(D)
    for n in range(8):
        for k in range(n,8,2):
            def f(x):
                z2=x*x/mass
                w=np.exp(-max(z2-6*(mass-1),0)**2/24)
                return 2*np.exp(-x*x/2)/np.sqrt(2*np.pi)*eval_hermitenorm(n,x)*eval_hermitenorm(k,x)*w/np.sqrt(factorial(n)*factorial(k))
            a=np.sqrt(6*(mass-1)*mass)
            v,e=quad(f,0,a,epsabs=1e-12);vv,ee=quad(f,a,np.inf,epsabs=1e-12)
            D[n,k]=D[k,n]=v+vv;quad_error[n,k]=quad_error[k,n]=e+ee
    B=np.zeros((T.shape[1],T.shape[1]))
    for n in range(8):
        for k in range(n,8,2):
            H=(P[n].T@P[k]).toarray();B+=D[n,k]*(H if n==k else H+H.T)
    W=A@L;C=W.T@B@W
    op=np.sqrt(max(0,np.linalg.eigvalsh((C+C.T)/2)[-1]));hs=np.sqrt(np.trace(C))
    v=np.sum(1/(K+mass));factor=np.exp(1.5*(mass-1)**2-(mass-1)*v/2+v*v/8)
    out=dict(scope='radial-Jensen true passive domination with uniform-mode weight; moment arithmetic still floating',mass=mass,groups=len(groups),max_quadrature_est_error=float(np.max(quad_error)),weight_min_eigen=float(np.linalg.eigvalsh(D)[0]),weighted_operator=float(op),weighted_HS=float(hs),comparison_factor=float(factor),conditional_mu_fee=float(.508*np.sqrt(factor)*op),elapsed=time.time()-t,weight_matrix=D.tolist())
    (here/'quartic_dual_radial_weight.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run4()
