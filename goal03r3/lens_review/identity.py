"""Endpoint identity and scalar low-power quadrature. No chain simulation."""
import os
for v in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[v]='1'
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
def finite():
    # K0 reversible, reflected state order reverses the sign of driving.
    pi=np.array([.2,.3,.3,.2])
    lane=np.array([[.5,.2,.2,.1],[.2,.4,.3,.1],[.1,.35,.4,.15],[.1,.25,.2,.45]])
    lane=.97*np.eye(4)+.03*lane
    eq=.97*np.eye(4)+.03*np.tile(pi,(4,1))
    P=np.array([.88,-.1,-.1,.88])
    def run(H):
        adj=H.T*pi[None,:]/pi[:,None]
        trial=lambda i: np.cos(i*.08)*H@P+np.sin(i*.07)*np.array([.5,-2,1.3,3])
        w=lambda i:1+.1*i*np.array([.05,.1,.07,-.08])
        y=np.vstack([P]+[trial(i) for i in range(1,65)])
        r=y[:-1]@H.T-y[1:]
        r[15]-=P
        R=np.stack([adj@w(i)-w(i+1) for i in range(63)])
        left=pi@(np.linalg.matrix_power(H,64)-np.linalg.matrix_power(H,48))@P
        main=sum(pi@((H-eq)@y[t]+(w(63-t)-1)*r[t]) for t in range(64))
        powers=[np.linalg.matrix_power(H,j) for j in range(63)]
        tail=sum((pi*R[i])@powers[62-i-t]@r[t] for i in range(63) for t in range(63-i))
        assert abs(left-main-tail)<5e-12
        # Centering any trial residual requires a primary correction.
        c=np.arange(64)/113
        shift=sum((1-pi@w(63-t))*c[t] for t in range(64))
        centered=sum((pi*R[i])@powers[62-i-t]@(r[t]-c[t]) for i in range(63) for t in range(63-i))
        assert abs(tail-centered-shift)<5e-12
        return left,np.array(main),tail,shift
    a=run(lane)
    b=run(lane[::-1,::-1])
    print('finite-state difference, primary, tail, shift',*map(float,a))
    print('finite-state telescoping errors',*[abs(x-y-z) for x,y,z,_ in (a,b)])
    assert abs(a[0]-b[0])<1.e-14
def gaussian():
    # Nonlinear passive potential, a true kink at y=x. Partial Gaussian translations.
    h=.02
    q=3.
    a=np.sqrt(1-2*h*q)
    m0=.8
    uv=lambda x:.7*x*x+x**4/24
    g=lambda x:1.4*x+x**3/6
    dg=lambda x:1.4+x*x/2
    x=m0
    d=(1-a)*x/h-g(x)
    F=.5
    def normal(y):return np.exp(-y*y/2)/np.sqrt(2*np.pi)
    def integ(f):return quad(f,-10,10,epsabs=2.e-13,epsrel=2.e-13,limit=260,points=[(x-a*x)/s,(-x-a*x)/s])[0]
    C=1+16*h/2*(d*d+F*F)
    s=np.sqrt(2*h*C)
    def gate(y):
        l=uv(x)-uv(y)+.5*(y-x)*(g(x)+g(y))+h/4*(g(x)**2-g(y)**2)
        J=g(x)-g(y)+dg(y)*(y-x-h*g(y))
        return np.exp(min(l,0)),J*(l<0)
    omega=1.73
    for t in (-1.,0.,.47,1.):
        m=x+h*(t*F-g(x))
        p=m*m-x*x+2*h
        beta=-1j*omega*h*q*q/4
        harmonic=(np.exp(-beta*x*x+beta*m*m/(1-4*h*beta))/np.sqrt(1-4*h*beta)).real
        def low(z,direct):
            y=a*x+s*z
            alpha,J=gate(y)
            price=normal((y-m)/np.sqrt(2*h))*np.sqrt(C)
            if direct:return price*alpha*(y*y-x*x)
            return price*(p*(alpha-np.cos(omega*h*q*q*(x*x-y*y)/4))+alpha*h*(m+y)*J)
        baseline=integ(lambda z:low(z,True))
        test=integ(lambda z:low(z,False))+p*harmonic
        print('scalar gate',t,'absolute error',abs(test-baseline))
        assert abs(test-baseline)<1.e-11
if __name__=='__main__':finite();gaussian()
