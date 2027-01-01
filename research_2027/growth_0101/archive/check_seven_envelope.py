"""Check the deterministic envelope against exact de-aliased synthetic Fourier fields."""
import numpy as np
from seven import envelope, a


def main():
    rng=np.random.default_rng(1701)
    ratios=[]
    for R in (4,5):
        n=4*R+1
        k=np.array(np.meshgrid(*([np.fft.fftfreq(n)*n]*3),indexing='ij')).round()
        freq=(k*k).sum(axis=0)
        def grad(X):
            return np.fft.ifftn(1j*k/R*np.fft.fftn(X),axes=(-3,-2,-1)).real
        def unit(X):
            return X/np.sqrt((X**2).mean())
        def force(X):
            return -X**3/18+a*(grad(X)**2).sum(axis=0)
        for i in range(32):
            p=rng.normal(size=freq.shape)
            Y=unit(np.fft.ifftn(np.fft.fftn(p)*((freq>0)&(freq<=R*R))).real)
            d=unit(np.fft.ifftn(np.fft.fftn(p)*(freq==1)).real)*(.02*i)
            q=(i-16)*.15
            X=q+Y
            e=d+np.sin(i)
            C=np.fft.fftn(e,norm='forward')
            coeff=C[(0,1,0,0),(0,0,1,0),(0,0,0,1)]
            direct=np.fft.fftn(force(X)-force(X-e),norm='forward')
            risk=np.linalg.norm(direct[(freq>1)&(freq<=R**2)])
            obs=np.array([q,(Y**2).mean(),(grad(Y)**2).sum(axis=0).mean(),(Y**3).mean(),(Y**4).mean()])
            est=envelope(obs[None,None,:],coeff[None,None,:],R).item()
            assert risk<=est+1.e-11
            if est>1.e-8:
                ratios.append(risk/est)
    print("PASS: 64 synthetic spatial tests, maximum risk/envelope ratio",max(ratios))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
