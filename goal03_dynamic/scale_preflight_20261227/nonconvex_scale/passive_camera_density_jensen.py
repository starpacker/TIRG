"""Exact conditional Gaussian polynomial expectation of physical passive log path density.
Jensen lower on actual observed passive density; numerical t integration diagnostic.
Unchanged physical original source/camera."""
import numpy as np,json,time
from pathlib import Path
from numpy.polynomial.legendre import leggauss
from active_calibration import Model,realnoise
M=Model(3,[1.],1);K=M.K;N=M.N;keys=np.asarray(M.keys);i0=M.i0;T=.016;frames=np.arange(5)*.004
camera=[M.idx[k]for k in [(1,0,0),(1,1,0),(1,2,0)]]
noises=np.array([.0007476619160650642,.00043839161449976796,.0002236587457687685])
# full momentum convolution for covariance hist; k range ±3 per direction.
shape=(25,25,25);offset=12
coords=tuple((keys+offset).T)
from scipy.signal import fftconvolve
class Jensen:
    def __init__(self,m=1.75):
        self.m=m;self.q=K+m;self.qv=self.q[camera]
        self.S=np.array([np.exp(-q*np.abs(frames[:,None]-frames[None,:]))/q+s*np.eye(5)for q,s in zip(self.qv,noises)])
        self.Sin=np.linalg.inv(self.S);self.L=np.linalg.cholesky(self.S)
        # exact Gaussian upper Z from negative quartic radial tangent, optimize only auxiliary bound
        V=(1/self.q).sum();a=m-1
        grid=np.linspace(0,12,1201);logs=[]
        for s in grid:
            ch=a/2-s/12;logs.append(s*s/24-.5*np.log(1-2*ch/self.q).sum() if np.all(1-2*ch/self.q>0)else 1e5)
        i=np.argmin(logs);self.Zlog_upper=float(logs[i]);self.Zlog_lower=a*V/2-V*V/8;self.Ztangent=float(grid[i])
        # for rank1 operator, use full differences to lookup Fourier M^2; FFT grid P handles sums up to6 without aliasing
        self.diff=keys[:,None,:]-keys[None,:,:]
        # M model FFT physical grid 4R+1≥13, no alias for two factors support±6.
        self.diff_coord=tuple((self.diff%M.P)[:,:,j]for j in range(3))
    def conditional(self,C,t):
        # complex visible modes proper circular; Hermitian partner has conjugate mean.
        X=np.zeros((len(C),N),complex);v=1/self.q.copy()
        for k,i in enumerate(camera):
            a=np.exp(-self.q[i]*np.abs(t-frames))/self.q[i];coef=a@self.Sin[k]
            X[:,i]=C[:,k,:]@coef;X[:,N-1-i]=X[:,i].conj()
            var=1/self.q[i]-coef@a;v[i]=v[N-1-i]=var
        return X,v
    def poly(self,X,v):
        q=self.q;alpha=self.m-1;V=v.sum();Vq=np.dot(q,v);F,QF=M.field(np.stack([X,q*X]));a2=np.sum(abs(X)**2,axis=1);q2=np.sum(q*abs(X)**2,axis=1)
        meanF2=np.mean(F*F,axis=(-3,-2,-1));meanF4=np.mean(F**4,axis=(-3,-2,-1))
        EH=alpha/2*(a2+V)-(meanF4+6*V*meanF2+3*V*V)/24
        lapH=alpha*N-N*(a2+V)/2
        qC=alpha*(q2+Vq)-np.mean(QF*(F**3+3*V*F)+3*Vq*(F**2+V),axis=(-3,-2,-1))/6
        c0=(alpha-V/2)*X-M.modes(F**3)/6
        # exact rank1 norm in real Fourier basis, complex matrix representation trace.
        from scipy.fft import fftn
        f2=fftn(F*F,axes=(-3,-2,-1))/M.P**3;L=-.5*f2[:,self.diff_coord[0],self.diff_coord[1],self.diff_coord[2]].copy()
        d=np.arange(N);L[:,d,d]+=alpha-V/2;rank1=np.sum(abs(L)**2*v[None,None,:],axis=(1,2))
        # rank2 norm: 1/2 sum_s |M_s|² sum_{p,q:k=s+p+q retained} v_p v_q.
        # rank3: 1/6 sum_{p,q,r:p+q+r retained} v_p v_q v_r.
        A=np.zeros((7,7,7));A[tuple((keys+3).T)]=v
        pair=fftconvolve(A,A,mode='full');triple=fftconvolve(pair,A,mode='full')
        # positive sums, negligible FFT errors only diagnostic
        rank3=sum(triple[tuple(k+9)]for k in keys)/6
        weight=np.array([sum(pair[tuple(k-s+6)]for k in keys if np.max(abs(k-s))<=6)for s in keys])
        rank2=.5*np.sum(abs(X)**2*weight,axis=1)
        c2=np.sum(abs(c0)**2,axis=1)+rank1+rank2+rank3
        EW=-.5*lapH+.5*qC-.25*c2
        return EH,EW,c2
    def run(self,C,nq=6):
        X0,v0=self.conditional(C,0);XT,vT=self.conditional(C,T);H0=self.poly(X0,v0)[0];HT=self.poly(XT,vT)[0];z=(H0+HT)/2-self.Zlog_upper
        nodes,weights=np.polynomial.legendre.leggauss(nq)
        for lo,hi in zip(frames[:-1],frames[1:]):
            for nd,w in zip(nodes,weights):
                t=(lo+hi)/2+(hi-lo)*nd/2;X,v=self.conditional(C,t);EW=self.poly(X,v)[1];z+=w*(hi-lo)/2*EW
        return z
def audit_cond(m=1.75):
    J=Jensen(m);rng=np.random.default_rng(202612270642);C=np.array([(rng.normal(size=(3,5))+1j*rng.normal(size=(3,5)))/np.sqrt(2)])
    C=np.einsum('kij,bkj->bki',J.L,C);X,v=J.conditional(C,.007);H,W,C2=J.poly(X,v)
    # independent Gaussian MC (sanity only) actual full physical W at conditional states.
    n=4096;Y=X+realnoise(rng,n,N)*np.sqrt(v);F,QF=M.field(np.stack([Y,Y*J.q]));R2=np.sum(abs(Y)**2,axis=1);alpha=m-1
    h=alpha*R2/2-np.mean(F**4,axis=(-3,-2,-1))/24;cv=alpha*Y-M.modes(F**3)/6;c2=np.sum(abs(cv)**2,axis=1);w=-.5*(alpha*N-N*R2/2)+.5*np.sum((J.q*Y.conj()*cv).real,axis=1)-.25*c2
    return dict(analytic=[float(H[0]),float(W[0]),float(C2[0])],MC=[float(x.mean())for x in [h,w,c2]],SE=[float(x.std(ddof=1)/np.sqrt(n))for x in[h,w,c2]])
def main(seed=202612270643,n=256):
    rng=np.random.default_rng(seed);t=time.time();out=[]
    for m in [1.75,2.974]:
        J=Jensen(m);C=(rng.normal(size=(n,3,5))+1j*rng.normal(size=(n,3,5)))/np.sqrt(2);C=np.einsum('kij,bkj->bki',J.L,C)
        z=[]
        for a in np.array_split(C,n//16):z.extend(J.run(a,4))
        z=np.array(z);norm=np.sum(abs(np.linalg.solve(J.L,C.transpose(1,2,0))).transpose(2,0,1)**2,axis=(1,2))
        out.append(dict(mass=m,normalizer_log_upper=J.Zlog_upper,normalizer_tangent=J.Ztangent,log_density_lower_quantiles=np.quantile(z,[0,.01,.05,.5,.95,1]).tolist(),observed_energy_quantiles=np.quantile(norm,[0,.05,.5,.95,1]).tolist(),fraction_lower_above_1e_3=float(np.mean(z>np.log(1e-3)))))
    res=dict(scope='Jensen exact conditional Gaussian log-density expectation formula; diagnostic floating quadrature/reference draws, no global observed density certificate',seed=seed,n=n,rows=out,conditional_MC_audit=audit_cond(),elapsed=time.time()-t)
    (Path(__file__).with_suffix('.json')).write_text(json.dumps(res,indent=2)+'\n');print(res,flush=True)
if __name__=='__main__':main()
