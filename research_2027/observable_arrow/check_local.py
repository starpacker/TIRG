"""Independent algebra checks, no use of stationary M1 samples."""
import numpy as np

rng=np.random.default_rng(4801)
R=3
m=19
k=np.array(np.meshgrid(*([np.fft.fftfreq(m)*m/R]*3),indexing="ij"))
k2=(k**2).sum(0)
mask=k2<=1+1e-12
def apply(x,symbol):
    return np.fft.ifftn(np.fft.fftn(x)*symbol).real
def proj(x):
    return apply(x,mask)
def grad2(x):
    return sum(apply(x,1j*q)**2 for q in k)
def dot(x,y):
    return (x*y).mean()
a=.18*np.sqrt(3)
# Deliberately construct a test vector orthogonal to the three potential
# gradients. It tests the algebra and is not a stationary current.
for j in range(6):
    x=proj(rng.normal(size=mask.shape))*7
    u=proj(rng.normal(size=mask.shape))
    kx=apply(x,k2)
    g=grad2(x)
    grad=proj(2*x*kx-g)
    def pot(z):
        return dot(z,grad2(z))
    eps=1.e-5
    assert abs((pot(x+eps*u)-pot(x-eps*u))/(2*eps)-dot(u,grad))<3.e-10
    assert np.max(abs(apply(x*x,k2)-2*x*kx+2*g))<1.e-11
    basis=np.array([proj(x*x),grad,.234*x-9*kx-proj(x**3)/18]).reshape(3,-1).T
    Q,_=np.linalg.qr(basis)
    B=a*proj(g)
    v=B-(Q@(Q.T@B.ravel())).reshape(x.shape)
    s=dot(v,v)
    assert s>1.e-6 and abs(dot(v,x*x))<1.e-12
    # Average over the three coordinate axes. Compare the curvature sign.
    coeff=(np.fft.fftn(v).conj()*np.fft.fftn(x*x)).real*mask/x.size**2
    def slope(r):
        return 2*(coeff*np.cos(k*r)).sum()/3
    def curvature():
        return -2*(coeff*k2).sum()/3
    assert abs(1.5*a*curvature()-s)<1.e-12
    assert abs(3*a*slope(.001)/1.e-6-s)<1.e-6
    # n*pi shifts repeat modulo 2R. Sum the infinite sampling series
    # by residue, using sum_{z in Z} (j+2R*z)^-2.
    period=2*R
    answer=-(1/3+2/(3*period**2))*slope(0.)
    for n in range(1,period):
        p=2/(period*np.sin(np.pi*n/period))**2
        answer+=(-1)**(n+1)*p*slope(n*np.pi)
    assert abs(answer-curvature())<1.e-12
# Rotating Ornstein-Uhlenbeck example with 2 real components.
for lam,w,D in [(1.,0.,.6),(1.3,1.1,.23),(.5,-.4,.3)]:
    C0=2*D/lam
    target=w*w*C0
    h=.0001
    for noise in [.1,.7]:
        c=C0*np.exp(-lam*h)*np.cos(w*h)
        inc=2*(C0-c)+2*noise**2
        est=(inc-2*noise**2-4*D*h)/h**2+2*D*lam
        assert abs(est-target)<.0003
# Unequal readings with equal channel means. Independent non-symmetric noise.
y=np.array([-3.,1.,2.])
z=np.roll(y,1)
p=np.array([2.,1.])/3
x=np.array([-1.,2.])
W=lambda Y,Z: np.mean(Z*Y**2-Y*Z**2)
w=sum(pi*pj*W(y+i,z+j) for i,pi in zip(x,p) for j,pj in zip(x,p))
assert abs(w-W(y,z))<1.e-12 and w!=0 and W(z,y)==-W(y,z)
print("PASS: potential gradient, spatial sign and factor, alias sum, time curvature, noise")
