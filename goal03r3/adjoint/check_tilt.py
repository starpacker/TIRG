"""Direct Fourier-grid verification of the deterministic two-variable gate envelope."""
import tiltball as b
from tiltball import np,q,q2,a,h,Q,K,sig
from scipy import fft
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'duality'))
import harmonic
harmonic.harmonic()
def passive(x):
    y=np.zeros((len(x),16,16,16),complex)
    idx=(slice(None),*b.wave.T)
    y[idx]=x
    U=fft.ifftn(y,axes=(1,2,3),norm='forward').real
    return (1+K)*x+fft.fftn(U**3,axes=(1,2,3),norm='forward')[idx]/6
def trial(n):
    rng=np.random.default_rng(1972841)
    X=harmonic.aux(rng,n)/np.sqrt(Q)
    E=harmonic.aux(rng,n)
    Y=a*X+sig*E
    G=passive(X)
    m=X-h*G
    sh=harmonic.marg
    u=harmonic.omega
    def exponent(x,m):return ((sh(x)@harmonic.k2)[:,None]*(1j*u)+sh(m)@harmonic.b)
    p0=exponent(X,m)
    f=harmonic.coef*np.exp(harmonic.slog+p0)
    l0=((b.sq(X)-b.sq(Y))@q2)
    ts=np.array([0.,.1,.25,.5,1.,1.5,2.,2.5,3.,4.,5.,6.])
    d0=b.d0(X,G,ts)
    ld=b.l_upper(X,Y,ts)
    print('t',ts)
    print('d0 median, max',np.median(d0,0),np.max(d0,0))
    print('L median, max',np.median(ld,0),np.max(ld,0))
    dmax=lmax=0.
    for j,t in enumerate(ts[1:],1):
        grad=(X-a*Y)*q2/np.sqrt(Q)
        noise=-sig*Y*q2
        for i in range(5):
            if i==0:w,z=grad,noise
            elif i==1:w,z=(X-m)*q2/np.sqrt(Q),0*X
            elif i==2:w,z=X*q2,0*X
            else:w,z=harmonic.aux(rng,n),harmonic.aux(rng,n)
            scale=t/np.sqrt(b.mag(w)**2+b.mag(z)**2)
            dx=w*scale/np.sqrt(Q)
            x=X+dx
            y=Y+a*dx+sig*z*scale
            p=exponent(x,x-h*passive(x))-p0
            err=abs((f*(np.exp(p)-1-p)).sum(1).real)
            dl=abs((b.sq(x)-b.sq(y))@q2-l0)
            dmax=max(dmax,np.max(err/d0[:,j]))
            lmax=max(lmax,np.max(dl/ld[:,j]))
            assert np.all(err<=d0[:,j]) and np.all(dl<=ld[:,j])
    print('max ratio gate, L',dmax,lmax)
if __name__=='__main__':trial(64)
