"""Population inversion for a real quartic Gibbs marginal; harmonic failure control."""
import numpy as np
from scipy.special import j0,j1

def recover(m,u,gain,sigma,angle):
    r,w=np.polynomial.legendre.leggauss(160)
    r=4*(r+1)
    w*=r*np.exp(-m*r*r/2-u*r**4/4)
    w/=w.sum()
    r*=gain
    t=(np.arange(100)+.5)/100
    c=np.cos(angle)
    mu=.5*(w@r**2)
    var=mu+sigma**2
    cross=c*mu
    # A two-dimensional isotropic law at fixed radius gives J0(rt).
    noise=np.exp(-.5*(sigma*t)**2)
    char=(j0(np.outer(t,r))@w)*noise
    proj=(j1(np.outer(t,r))@(r*w))*noise
    A=proj+sigma**2*t*char
    B=c*proj
    P=A-t*var*char
    Q=B-t*cross*char
    if u==0:
        assert abs(P).max()<1.e-12 and abs(Q).max()<1.e-12
        return
    hat_c=P@Q/(P@P)
    hat_noise=var-cross/hat_c
    np.testing.assert_allclose([hat_c,hat_noise],[c,sigma**2],atol=1.e-10)
    # Check reparametrization in measured units with independent radial moments.
    J=m+2*u*mu*2/gain**2
    force=((m+u*(r/gain)**2)*r/gain)**2
    np.testing.assert_allclose(J,w@force/2,atol=1.e-10)
    D,b=.7,.9
    actual=2*J*b*b/D
    primed=2*(m/gain**2+4*u*mu/gain**4)*(b*gain**2)**2/(D*gain**2)
    np.testing.assert_allclose(actual,primed,atol=1.e-10)
    return P@P/len(P)

if __name__=='__main__':
    for angle in (.2,np.pi/6,.91,1.4):
        for g in (.8,1.,2.):
            for noise in (.2,.4,1.):
                recover(1.1,.25,g,noise,angle)
                recover(1.2,0.,g,noise,angle)
    print("PASS: angle, noise and gain cancellation in 36 quartic designs plus 36 Gaussian failures")
