"""Algebra controls for static Cauchy and the new deterministic conditional gate."""
import sys
from pathlib import Path
from fractions import Fraction as Q
from onefield import np,estimate,basis
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/fold'))
from exact import chain,read
def test_charge():
    P=chain(0)[0]*Q(1,408)
    K=chain(1)[0]*Q(1,408)
    L=chain(-1)[0]*Q(1,408)
    s=[3,4,5,0,1,2]
    assert np.array_equal(P,P.T) and np.array_equal(L,K[s][:,s])
    z=max(sum(K[i,j]**2/P[i,j] for j in range(6)) for i in range(6))
    assert z>1
    u=np.array([1,-2,3,-1,2,-3])*Q(1,5)
    B=1+u+u*u/2
    alpha=(B*B+B[s]*B[s])/2
    assert np.array_equal(alpha,(1+u*u/2)**2+u*u)
    g=np.array([1,4,-1,-5,0,2])*Q(1,6)
    # f has a known parity, g need not.
    for f in (u,u*u):
        for lag in range(3):
            p=np.linalg.matrix_power(P,lag)
            k=np.linalg.matrix_power(K,lag)
            lhs=(f*B)@k@g/6
            term=(g*g)@p@alpha/6
            assert lhs**2 <=z**lag*term*(f@f/6)
            assert lhs**2 <=z**lag*(alpha@(f*f)/6)*(g@g/6)
            assert (term-(g@g/6))**2 <= ((alpha-1)@(alpha-1)/6)*(g**2@g**2/6)
    print('exact sign-orbit and direct orders, parity even/odd, lag 0,1,2 PASS')
def test_field():
    D,q,_=basis(13)
    # deterministic fields, including constants and pure Fourier legs
    t=np.arange(123)
    x=np.vstack([np.sin(t*a+.25)*np.cos(t*b)/np.sqrt(q+1) for a,b in ((.4,.2),(1.,2.),(3.,4.))])
    x=np.vstack([x,np.eye(123)[[0,2,14,50,99]]*.2])
    direct=np.array(estimate(x,13))
    other=np.array(estimate(x,17))
    assert np.max(abs(direct-other)/(1+abs(direct)))<1e-12
    # Independent DFT applied to fields, checking the entire conditional-loss price.
    m=16
    k=np.fft.fftfreq(m)*m
    j=np.stack(np.meshgrid(k,k,k,indexing='ij'))
    w=1+9*(j*j).sum(0)
    proj=w<=82
    plane=np.isin(w,[10,19,46])
    h=.001
    e=np.sqrt(2*h)
    for row,x0 in enumerate(x):
        def norm(t):return np.vdot(t,t).real
        def fft(F):return np.fft.fftn(F,norm='forward')*proj
        def inv(z):return np.fft.ifftn(z,norm='forward').real
        X=(x0@basis(m)[0]).reshape(m,m,m)
        xh=fft(X)
        def G(t):return w*t+fft(inv(t)**3)/6
        v=h*G(xh)
        b=G(xh-v)
        U=inv(xh-v)
        bf=inv(b)
        A=w*b+fft(U**2*bf)/2
        op=82+np.sqrt(45*np.mean(U**4))/2
        T=408471+6495*np.mean(U**2)+123*np.mean(U**4)/4
        mean=h*(norm(b)-norm(G(xh)))/4+np.mean(X*inv(v)**3)/12+h*h*T/2
        vv=h**3*norm(A)/2+h**4*op**2*T/2
        main=.5*(mean+np.sqrt(vv+mean**2))
        weight=np.exp(np.mean(X**2)/2-np.mean(X**4)/24)
        R=(3*h*h*123**2*np.mean(U**2)+15*e**6*123**3/36)
        V=h**2*((123*np.mean(U*bf))**2+246*np.mean(U**2*bf**2))+15*e**6*123**2*norm(b)/36
        grad=h*(2*np.sqrt(V)+2*e*np.sqrt(T*R)+R)/4
        t1=e**3*np.sqrt(15*norm(xh))*123/24
        t2=e**2*np.sqrt((123*np.mean(X*inv(v)))**2+246*np.mean(X**2*inv(v)**2))/4
        t3=e*np.sqrt(123*norm(v)*np.mean(X**2*inv(v)**2))/(4*np.sqrt(2*np.pi))
        cap=1-np.exp(-(main+grad+t1+t2+t3))
        compare=np.r_[weight,norm(G(xh)*plane),cap,main,grad,t1+t2+t3]
        assert np.max(abs(direct[:,row]-compare)/(1+abs(compare)))<1e-12
    print('q-grid 13,17 and DFT16 deterministic cross-check PASS')
if __name__=='__main__':
    assert __debug__
    test_charge()
    test_field()
