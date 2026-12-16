"""Finite trigonometric control with an exactly integrated quadratic argument."""
import innovation as tr
from odd import *
from scipy.fft import dct
st=tr.st
r=tr.r
def harmonic(N=72):
    global groups,sh,omega,coef,b,slog,k2,visible
    # Fourier series of min(1,exp(1-|1-x|)), period five
    sh=np.unique(K)
    groups=(K[:,None]==sh[None,:]).astype(float)
    omega=np.arange(N+1)*np.pi/2.5
    u=omega
    F=np.sinc(u/np.pi)+(np.cos(u)-u*np.sin(u)-np.exp(-1.5)*(-1.)**np.arange(len(u)))/(1+u*u)
    coef=F/2.5*(1+(u>0))*np.exp(-1j*u)
    k2=.25*h*(sh+q[61])**2
    beta=-1j*k2[:,None]*omega
    d=1-4*h*beta
    b=beta/d
    slog=-.5*groups.sum(0)@np.log(d)
    visible=K==9
def marg(x):
    return (x.real*x.real+x.imag*x.imag)@groups
def prices(x,G,F):
    mx=marg(x)
    L=(mx@k2)[:,None]*(1j*omega)
    term=coef*np.exp(slog+L)
    out=np.empty((len(x),3))
    for j,sign in enumerate((1,-1,0)):
        M=x-h*G+h*sign*F
        out[:,j]=np.sum(term*np.exp(marg(M)@b),axis=1).real
    return out
def get(x,y):
    ell=(marg(x)-marg(y))@k2
    return (np.exp(1j*ell[:,None]*omega)@coef).real
def initialize(x,fn):
    lo=tr.initialize(x,fn)
    _,_,_,G,_,F,_=fn(x,x)
    l0=lo*(prices(x,G,F)[:,None,:]-lam)
    tr.explicit+=np.stack([((l0[:,:,0]+l0[:,:,1])*.5)@r.LO, ((l0[:,:,0]-l0[:,:,1])*.5)@r.LO, ((l0[:,:,0]+l0[:,:,1])*.5-l0[:,:,2])@r.LO],1)
    return lo
cache=None
def residual(fn,x,y,bx):
    global cache,J0
    if cache is not x:
        cache=x
        J0=initialize(x,fn)
    _,_,ell,G,Y,F,J=fn(x,y)
    C=gaussian(G,x,y)
    al=np.exp(np.minimum(ell,0))
    E=scalar(y-x+h*G,F)/2
    p=np.exp(-h*norm(F)/4)
    o=C*p*np.sinh(E)
    e=C*p*np.cosh(E)
    D=r.form(y)-bx
    ve,vo=np.split(D@r.RO,2,1)
    lo=r.low(x,y,ell,G,F,J)*al[:,None,None]-get(x,y)[:,None,None]*J0
    u=.5*((e+o)[:,None]*lo[:,:,0]+(e-o)[:,None]*lo[:,:,1])
    v=.5*((e+o)[:,None]*lo[:,:,0]-(e-o)[:,None]*lo[:,:,1])
    s=(al-lam)[:,None]
    even=s*(e[:,None]*ve+o[:,None]*vo)+u@r.LO
    odd_=s*(e[:,None]*vo+o[:,None]*ve)+v@r.LO
    center=s*((e-C)[:,None]*ve+o[:,None]*vo)+(u-C[:,None]*lo[:,:,2])@r.LO
    return np.stack((even,odd_,center),1)+tr.explicit
if __name__=='__main__':
    harmonic()
    t=np.linspace(-1.5,1.5,1024)
    print('control max difference',abs((np.exp(1j*t[:,None]*omega)@coef).real-np.exp(np.minimum(t,0))).max())
    st.setup=tr.prep
    r.residual=residual
    st.pilot(*map(int,sys.argv[1:]),file='harmonic.npz')
