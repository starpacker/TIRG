"""Monomial finite-harmonic projection audit on synthetic movies only."""
from camera_phase_control import *
def rotate_third(X,alpha):
    theta=np.zeros(X.shape[:-2]+(3,));theta[...,2]=alpha
    return scramble(X,theta)
def odd_projection(f,X):
    return (f(X)-f(rotate_third(X,np.pi)))/2
def neutral_degree8(f,X):
    """Only translation-invariant polynomial f of total degree <=8."""
    return sum(f(rotate_third(X,2*np.pi*j/3))for j in range(3))/3
def audit():
    rng=np.random.default_rng(202612270875);X=rng.normal(size=(20,5,3))+1j*rng.normal(size=(20,5,3));rows=[]
    for cam in ['A','B']:
        q=qmap[cam]
        def mon(Y,n):
            a=n*q;out=np.ones(Y.shape[0],complex)
            for j,k in enumerate(a):out*= (Y[:,j,j] if k>=0 else Y[:,j,j].conj())**abs(k)
            return out
        for n in (-2,-1,0,1,2):
            f=lambda Y:mon(Y,n);z=f(X);p=odd_projection(f,X);v=neutral_degree8(f,X)
            # relative to monomial scale
            e1=float(np.max(abs(p-(z if n%2 else 0)))/(1+np.max(abs(z))))
            e2=float(np.max(abs(v-(z if n==0 else 0)))/(1+np.max(abs(z))))
            assert max(e1,e2)<1e-12
            rows.append(dict(camera=cam,harmonic=n,odd_projection_error=e1,neutral_projection_error=e2))
    o=dict(scope='synthetic invariant monomials degree<=8 only, no physical samples',seed=202612270875,rows=rows)
    (Path(__file__).resolve().parent/'camera_closure_finite_projection_audit.json').write_text(json.dumps(o,indent=2)+'\n');print(max(max(x['odd_projection_error'],x['neutral_projection_error'])for x in rows))
if __name__=='__main__':audit()
