"""Finite rational reverse-innovation check and independent Fourier Hessian checks."""
from fractions import Fraction as F
from fiber import *
def finite():
    P=[[5,1,2,2],[2,3,3,2],[1,1,4,4],[3,2,1,4]]
    K=[[2,3,4,1],[1,5,1,3],[2,5,2,1],[1,4,3,2]]
    n=4
    S=range(n)
    P=np.array(P)*F(1,10)
    K=np.array(K)*F(1,10)
    a=F(3,4)
    x=np.array([1,2,-2,5],object)
    y=np.array([2,-1,6,-3],object)
    D=np.array([1,-3,2,5])*F(1,7)
    G=np.array([-1,-3,8,2])*F(1,11)
    c,e,b0=F(11,18),F(4,7),F(5,6)
    def ell(i,k):return c*(y[i]-b0*y[k])*D[k]-e*(x[i]-a*x[k])*G[k]
    def gate(i,j):return min(P[i,j],P[j,i])/P[i,j]
    def step(T):
        R=T.copy()
        R[:]=0
        for i in S:
            for j in S:
                R[i,j]+=T[i,j]*gate(i,j)
                R[i,i]+=T[i,j]*(1-gate(i,j))
        return R
    Q=step(P)
    J=step(K)
    assert np.array_equal(Q,Q.T)
    p=np.array([1,1,1,1],object)
    w=np.array([1,-1,3,5])*F(1,2)
    def L(i,j):return K[i,j]/P[i,j]
    def trial(i,j):return max(F(-2),min(F(2),w[i]*L(i,j)))
    for t in range(4):
        wn=w+np.array([3,2,-4,1])*F(1,5)
        err=p-w
        forward=backward=paid=cor=0
        eta=proj=m2=0
        for k in S:
            f=sum(Q[k,i]*ell(i,k) for i in S)
            hfg=c*((Q@y)[k]-b0*y[k])*D[k]-e*((Q@x)[k]-a*x[k])*G[k]
            assert f==hfg
            for j in S:
                for u,v,i,T in ((j,k,j,gate(k,j)*P[k,j]),(k,j,k,(1-gate(k,j))*P[k,j])):
                    M=ell(i,k)-f
                    z=err[u]*L(u,v)
                    z0=(err@J)[k]
                    click=w[u]*L(u,v)-trial(u,v)
                    paid+=T*trial(u,v)*ell(i,k)
                    cor+=T*((z-z0+click)*M+(z+click)*f)
                    eta+=T*(z-z0)**2
                    proj+=T*z**2
                    backward+=T*p[u]*L(u,v)*ell(i,k)
            for i in S:forward+=p[i]*J[i,k]*ell(i,k)
        assert forward==backward==paid+cor
        assert eta==proj-sum(x*x for x in err@J)
        p=p@J
        w=wn
    print('rational MH with asymmetric proposals, retained rejection, signed trial, clipping, residual innovation PASS')
def static():
    meta,fn=b.force.prepare()
    t=np.arange(123)
    def vectors(a,tau):
        y=np.array([np.sin(t*(a+j)+tau)+1j*np.cos(t*(a-j)+tau) for j in range(8)])
        return (y+y[:,::-1].conj())*a/np.sqrt(q)
    z,u,y=map(lambda a:vectors(a,.25+a),(.19,.12,.16))
    T=fn(z,u)
    W=np.exp(.5*norm(z)-T[0])
    _,D1,G1=b.leg(z,u,T)
    d,g=D1[:,0],G1[:,0]
    Z=z[:,tri]
    r=ell(Z,Z,d,g)
    bound,raw=scales((W,T[3],T[5],d,g,Z,r,z))
    m=16
    freq=(np.fft.fftfreq(m)*m).astype(int)
    k=np.stack(np.meshgrid(freq,freq,freq,indexing='ij'))
    L=1+9*(k*k).sum(0)
    mask=L<=82
    assert np.array_equal(k[:,mask].T[np.lexsort(k[:,mask][::-1])],b.force.wave)
    pts=tuple(b.force.wave.T)
    def ifft(x):
        X=np.zeros((m,m,m),complex)
        X[pts]=x
        return np.fft.ifftn(X,norm='forward').real
    def fft(x):return np.fft.fftn(x,norm='forward')[pts]
    def Q(x):return (q-1)*x+fft(ifft(x)**3)/6
    def F0(x):return .01*(2*fft(ifft((q-2)*x)*ifft(x))-(q-2)*fft(ifft(x)**2))
    for k in range(8):
        x=z[k]
        X=ifft(x)
        U=u[k]
        dx=U-x
        ux=ifft(U)
        DG=fft((6*X+4*ifft(dx))*ifft(dx)**2/12-h*ifft(Q(U))*ux**2/2)-h*(q-1)*Q(U)
        def norm2(v):return np.vdot(v,v).real
        log=(np.mean(ifft(dx)**3*(X+ux))/24+h/4*(norm2(Q(x))-norm2(Q(U))))
        assert abs(log-T[2][k])<1e-11
        assert np.max(abs(Q(x)-T[3][k]))<1e-11 and np.max(abs(F0(x)-T[5][k]))<1e-11
        assert np.max(abs(DG[tri]-T[6][k,tri]))<1e-11
        # Explicit real-coordinate gradient and Hessian of the signed readout.
        bases=np.eye(123,dtype=complex)
        for i in range(61):
            J=122-i
            bases[i,i]=bases[i,J]=2**(-.5)
            bases[J,i]=1j*2**(-.5)
            bases[J,J]=-1j*2**(-.5)
        V=bases[(q==11)|(q==20)|(q==47)]
        M=x-h*Q(x)
        def value(Y):
            Y=np.atleast_2d(Y)[:,tri]
            return ell(Y,Z[k:k+1],d[k:k+1],g[k:k+1])
        m0=value(M)
        A=(value(M+V)-value(M-V))/2
        hess=np.stack([value(M+v+V)-value(M+v)-value(M+V)+m0 for v in V])
        assert np.max(abs(np.trace(hess,axis1=0,axis2=1)))<1e-12
        hs=np.linalg.norm(hess,axis=(0,1))
        grad=np.linalg.norm(A,axis=0)
        truth=2*W[k]*(np.maximum(abs(m0[0]),abs(r[k]))+.8*s*grad+.001415*hs).sum()
        assert abs(truth-raw[k])<1e-12
        assert np.max(abs(value((1-h*.975*(q+.67))*x)))<1e-12
    print('16^3 DFT, sign and rejection gate derivatives, full 42x42 Hessians, radial anchor PASS')
if __name__=='__main__':
    assert __debug__
    finite()
    static()
