"""Independent checks of temporal inversion and all K_d projections."""
import numpy as np

def angle_quad():
    alpha=np.arange(48)*np.pi/24
    rng=np.random.default_rng(901)
    for _ in range(10):
        a,b=rng.normal(size=2)+1j*rng.normal(size=2)
        for S in (-1,1):
            for T in (-1,1):
                first,last=(a,b) if T==1 else (b,a)
                U=first*np.exp(1j*alpha)
                V=last*np.exp(1j*alpha)
                for phi in (.11,np.pi/6,1.03):
                    y=U.real
                    for cubic in (False,True):
                        expected=np.conj(first)*last/2
                        expected=expected.real+1j*S*expected.imag
                        if cubic:
                            expected*=(abs(a)**2+abs(b)**2)/2
                        vals=[]
                        for d in (-1,1):
                            z=(V*np.exp(-1j*d*S*phi)).real
                            low,high=np.sort([y,z],axis=0)
                            factor=(2/3)*(low**2+high**2) if cubic else 1
                            vals.append(np.mean(low*high*factor)*(1/np.cos(phi)+1j*d/np.sin(phi)))
                        np.testing.assert_allclose(np.mean(vals),expected,atol=1.e-12)

def ring_quad():
    nodes,weights=np.polynomial.legendre.leggauss(96)
    x=(1+nodes)/2
    for N in (5,9,17,33):
        q=2*np.pi*np.arange(N)/N
        m,c=1.1,.3
        eig=m+2*c*(1-np.cos(q))
        for D,b in ((.7,.9),(.7,0.),(.5,3.2)):
            for H in (.001,.1,2.7,7.,20.):
                wave=np.exp((-D+1j*b)*H*x[:,None]*eig)
                U=(wave/eig).mean(axis=1)
                U1=(wave/eig*np.cos(q)).mean(axis=1)
                V=(m+2*c)*U-2*c*U1
                U0=(1/eig).mean()
                for S in (-1,1):
                    X=lambda w:w.real+1j*S*w.imag
                    denominator=H*(weights@((1-x)*X(V)))/2
                    A=D*m*H
                    bound=(1+np.expm1(-A)/A)/(m+2*c)/abs(-D+1j*b)
                    assert abs(denominator)>=bound
                    lam=(weights@X(U)/2-U0)/denominator
                    np.testing.assert_allclose(lam,-D+1j*S*b,atol=1.e-10)
    # One shared unknown sign is allowed, losing signs independently is not.
    assert abs((weights@U.real/2-U0)/(H*(weights@((1-x)*V.real))/2) - (-D+1j*b))>1.

if __name__=="__main__":
    angle_quad()
    ring_quad()
    print("PASS: signed projection, symmetric cubic, all lag windows, common-sign condition")
