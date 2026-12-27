"""Audit exact gradient/Laplacian split of actual Fourier active drift.
Artificial field arrays only, no equilibrium or physical trajectory samples.
"""
from field_static_preflight import *
def run():
    rng=np.random.default_rng(202612271020);rows=[]
    for R,r in [(3,1.3109702761792865),(4,-.170406427386246),(5,-1.7469919641889482)]:
        M=FieldModel(R,[(r,0.)],1);X=.05*realnoise(rng,4,M.N);U=.1*realnoise(rng,4,M.N);F=M.field(X);KF=M.field(X*M.K)
        # b=|∇φ|², grad V=φKφ+(K/2)Pφ²; V=1/2<φ²,Kφ>
        a=M.modes(F*KF);d=.5*M.K*M.modes(F*F);b=a-d;grad=a+d;w=2*d
        err=float(np.max(abs(b-grad+w)))
        def V(x):return .5*np.mean(M.field(x)**2*M.field(x*M.K),axis=(-3,-2,-1))
        eps=1e-5;fd=(V(X+eps*U)-V(X-eps*U))/(2*eps);truth=np.sum((grad.conj()*U).real,axis=-1)
        ferr=float(np.max(abs(fd-truth)));assert err<1e-12 and ferr<1e-7
        Z=.1*realnoise(rng,4,M.N);ip=lambda x,y:np.sum((x.conj()*y).real,axis=-1)
        def bfun(x):
            f=M.field(x);return M.modes(f*M.field(x*M.K))-.5*M.K*M.modes(f*f)
        dU=(bfun(X+eps*U)-bfun(X-eps*U))/(2*eps);dZ=(bfun(X+eps*Z)-bfun(X-eps*Z))/(2*eps)
        curl=ip(Z,dU)-ip(dZ,U)
        comm=-2*(M.K*M.modes(F*M.field(U))-M.modes(F*M.field(U*M.K)))
        cerr=float(np.max(abs(curl-ip(Z,comm))));assert cerr<1e-7
        rows.append(dict(R=R,N=M.N,algebra_max=err,gradient_FD_max=ferr,curl_commutator_FD_max=cerr))
    out=dict(scope='artificial Fourier arrays, exact active Laplacian split and gradient FD; no stationary or physical data',seed=202612271020,rows=rows)
    Path('active_gradient_laplacian_split_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
