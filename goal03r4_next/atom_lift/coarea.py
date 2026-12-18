"""Pointwise deterministic 123-mode rejection-cost diagnostics. No dynamics or proposal draws."""
import os,math
for key in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from scipy.special import ndtr
h=.001
s=np.sqrt(2*h)
n=123
B=.246
C=12.99
H=816.942
def norm(x):return np.sqrt(np.mean(x*x))
def dot(x,y):return np.mean(x*y)
def pnorm(x,p):return np.mean(abs(x)**p)**(1/p)
def inverse(x):return np.fft.ifftn(x,norm='forward').real
def four(x):return np.fft.fftn(x,norm='forward')
def relu(x):return np.maximum(0.,x)
class Fiber:
    def __init__(self,m=13):
        assert m>12
        k=np.rint(np.fft.fftfreq(m)*m).astype(int)
        f=np.stack(np.meshgrid(k,k,k,indexing='ij'))
        a=(f*f).sum(0)
        p=(a<=9).astype(float)
        assert p.sum()==n
        self.m=m
        self.wave=f
        self.Q=(1+9*a)*p
        self.P=p
        self.vis=np.zeros_like(p)
        for v in [(1,0,0),(1,1,0),(1,2,0),(2,1,0)]:
            self.vis[v]=self.vis[tuple(-np.array(v))]=1
        self.tr2=(self.Q**2).sum()
        self.tr3=(self.Q**3).sum()
        self.tr4=(self.Q**4).sum()
        assert self.tr2==408471 and self.Q.sum()==6495
        # K2 on pair spectrum. K3 is needed only on the physical modes.
        kernel=inverse(p)
        self.K2=np.rint(four(kernel**2).real)
        self.K3=np.rint(four(kernel**3).real)*p
        self.K4=(self.K3*p).sum()
        q1=inverse(self.Q)
        q2=inverse(self.Q**2)
        self.L3=np.rint(four(3*kernel**2*q1).real)*p
        self.M3=np.rint(four(3*kernel**2*q2+6*kernel*q1**2).real)*p
        ids=np.argwhere(p)
        self.sums=tuple((ids[:,None,:]-ids[None,:,:]).transpose(2,0,1))
        acts=self.Q[p>0]
        self.addq=acts[:,None]+acts[None,:]
        assert self.K2.sum()==123**2
        # Sharp elementary 4-norm bound: |z|∞ <= sqrt(n)|z|₂.
        self.C4=n**.25
    def proj(self,r):return inverse(self.P*four(r))
    def lin(self,r):return inverse(self.Q*four(r))
    def G(self,r):return self.lin(r)+self.proj(r**3)/6
    def kin(self,r):return self.lin(r)-self.proj(r)
    def force(self,r):return .01*(2*self.proj(r*self.kin(r))-self.kin(r*r))
    def deriv(self,x,b):return self.lin(b)+self.proj(x*x*b)/2
    def dforce(self,x,b):
        return .02*(self.proj(b*self.kin(x)+x*self.kin(b))-self.kin(x*b))
    def D(self,x,z):return h*(norm(self.G(z))**2-norm(self.G(x))**2)/4-np.mean((z+x)*(z-x)**3)/24
    def Dmean(self,x,m):
        q=self.lin(m)
        local=h*(norm(q)**2+H-norm(self.G(x))**2)/4
        local+=h*np.mean(q*(m**3+3*B*m)+3*C*(m*m+B))/12
        local-=np.mean((m+x)*(m-x)**3+6*B*m*(m-x)+3*B*B)/24
        a,b=m**3+3*B*m,m*m+B
        extra=norm(self.proj(a))**2+9*s*s*dot(inverse(self.K2*four(b)),b)
        extra+=18*s**4*dot(inverse(self.K3*four(m)),m)+6*s**6*self.K4
        return local,h*extra/144
    def moments(self,x,m,b,w):
        # Exact contractions of the means and first chaoses of D and delta D.
        q=self.lin(m)
        pi=self.proj
        q0=self.lin
        t=m*m+B
        u=m**3+3*B*m
        v=pi(u)
        p2=inverse(self.K2*four(t))
        p3=inverse(self.K3*four(m))
        c0=h*q0(q)/2+h*q0(u)/12+pi(h*(q*t+2*C*m)/4-(2*u-3*x*t+x**3)/12)
        c6=h/24*pi(t*v+6*s*s*m*p2+6*s**4*p3)
        c=c0+c6
        dmu=dot(c,w)-h/2*dot(self.G(x),self.deriv(x,b))+dot((u-3*m*x*x+2*x**3)/12,b)
        dg=h/2*(q0(q0(w))+.5*q0(t*w)+.5*pi(t*q0(w))+pi((m*q+C)*w))
        dg+=pi(-(t-m*x)*w/2+(t-x*x)*b/4)
        dw=2*m*w
        dg+=h/24*pi(dw*v+3*t*pi(t*w)+6*s*s*(w*p2+m*inverse(self.K2*four(dw)))+6*s**4*inverse(self.K3*four(w)))
        return s*c0,s*c,dmu,s*dg
    def local(self,x,m):
        # Only pointwise one- and two-coordinate Gaussian moments are needed.
        t=m*m+B
        t4=m**4+6*B*m*m+3*B**2
        t6=m**6+15*B*m**4+45*B**2*m*m+15*B**3
        t8=m**8+28*B*m**6+210*B**2*m**4+420*B**3*m*m+105*B**4
        self.t=t
        self.t4=t4
        self.u4,self.u6,self.u8=[np.mean(z)**(1/p) for z,p in zip((t4,t6,t8),(4,6,8))]
        # phi=z*(h² Qz-h(z-x)); store the joint scalar mean and second moment.
        f=h*h*self.lin(m)-h*(m-x)
        cov=h*h*C-h*B
        v=h**4*H+h*h*B-2*h**3*C
        self.f=f;self.v=v;self.cov=cov
        self.x=x
        self.phi=m*f+cov
        self.phi2=t*(f*f+v)+4*m*f*cov+2*cov*cov
        self.h6=h*h*np.sqrt(n)*(self.u8**4/4+self.C4*self.u4*self.u6**3/6)
    def nonlinear(self):
        b=h*h*np.sqrt(self.tr2)*self.u4**2+np.sqrt(n*np.mean(self.phi2))
        cross=h*h*(h*h*self.tr3*np.mean(self.t)+self.tr2*np.mean(self.phi))
        A=h**4*self.tr4+2*cross+b*b
        return np.sqrt(A/2)
    def direction(self,m,t,L=0.):
        # RMS norm of (H_D-L I) t, including the projected sixth degree.
        base=norm(h*h*self.lin(self.lin(t))-L*t)
        rest=h*h/2*(82*norm(np.sqrt(self.t4)*t)+norm(np.sqrt(self.t4)*self.lin(t)))
        return base+rest+norm(np.sqrt(self.phi2)*t)+norm(t)*self.h6
    def err_g(self,m,b,w):
        r=h*h*self.lin(w)-h*(w-b)
        y=(w*self.f+m*r)**2+self.v*w*w+B*r*r+2*self.cov*w*r
        p=2*h*h*np.sqrt(self.tr2)*norm(w*np.sqrt(self.t))+np.sqrt(n*np.mean(y))
        z4=np.mean(w**4*self.t4)**.25
        a4=np.mean(w**4*(m**8+28*B*m**6+210*B**2*m**4+420*B**3*m*m+105*B**4))**.25
        q=h*h*np.sqrt(n)*(z4*self.u8**2+self.C4*(pnorm(w,4)*self.u6**3+3*self.u4*a4)/6)
        # Exact HS norms of the retained quadratic and cubic chaoses.
        avg_hess=h*h*self.addq*four(m*w)[self.sums]+four(w*self.f+m*r)[self.sums]
        amp=norm(np.abs(avg_hess))*n
        W=four(w)
        T=h*four(b)+(h*h*self.Q-2*h)*W
        fluct=s*s*np.sum(self.K3*abs(T)**2+2*h*h*self.L3*(W*T.conj()).real+h**4*self.M3*abs(W)**2)
        assert fluct>=-1e-18
        fast=np.sqrt(amp**2/2+max(0,fluct)/6)
        return min(p/np.sqrt(2),fast)+q/np.sqrt(2)
    def hermite(self,x,m,e):
        # Order 2,3,4 mean coefficients of the lower quartic.
        t=s*e
        A=h/4*norm(self.lin(t))**2
        A+=h/4*dot(self.lin(m)*m+C,t*t)+h/4*dot(self.lin(t)*t,m*m+B)
        A-=dot((m*m-m*x+B),t*t)/4
        a3=h/12*(dot(self.lin(m),t**3)+3*dot(m*self.lin(t),t*t))
        a3-=dot(2*m-x,t**3)/12
        a4=h/12*dot(self.lin(t),t**3)-np.mean(t**4)/24
        return A,a3,a4
def floor_r(mu,d,remainder,coeff):
    # Any half-space along the 1st chaos. P(D>0) need not be known.
    out=[]
    def support(M1,M2):
        if M1<=0:return 0
        return M1**2/M2*(-np.expm1(-M2/M1))
    out.append(support(mu,mu*mu+d*d+remainder**2))
    if d<=1e-13:return max(out)
    for t in np.arange(-6,8,.05):
        p=ndtr(-t);a=np.exp(-t*t/2)/np.sqrt(2*np.pi)
        H=[1,t,t*t-1,t*(t*t-3),t**4-6*t*t+3]
        R=a*sum(v*H[j-1] for j,v in enumerate(coeff,2))
        LR=a*sum(v*(H[j]+j*H[j-2]) for j,v in enumerate(coeff,2))
        M1=p*mu+a*d+R
        M2=p*(mu**2+d**2)+(2*mu*d+t*d*d)*a+2*(mu*R+d*LR)+remainder**2
        out.append(support(M1,M2))
    return max(out)
def hinge(mu,k):
    if k==0:return abs(mu)
    t=abs(mu)/k
    return abs(mu)*ndtr(t)+k*np.exp(-t*t/2)/np.sqrt(2*np.pi)
def budget(o,x,m,b,w,theta):
    o.local(x,m)
    c0,c,dmu,dg=o.moments(x,m,b,w)
    mu,m6=o.Dmean(x,m)
    a=norm(c)
    rem=o.nonlinear()
    scale=norm(c0)
    den=floor_r(mu,scale,rem,None if scale<=1e-13 else o.hermite(x,m,c0/scale))
    if den<=0:return dict(mu=mu+m6,r=0.)
    sd=np.hypot(a,rem+o.h6/np.sqrt(2))
    # Drift-induced derivative and tangential current.
    p=o.err_g(m,b,w)
    k=norm(dg)
    bound=hinge(dmu,k)+p/2
    alt=bound
    if a>1e-13:
        u=c/a
        d=dot(u,dg)
        t=dg-d*u
        b0=norm(t)
        if b0>1e-15:
            t=t/b0
            shift=h*h*(norm(o.lin(u))**2+norm(o.lin(t))**2)/2
            rot=np.sqrt(2)*np.hypot(o.direction(m,u,shift),o.direction(m,t,shift))
            alt=hinge(dmu,abs(d))+(p+b0*rot/a)/2
    if norm(x)==0:bound=alt=0.
    core=min(bound,alt)
    # Finite-tilt remainder. Equal-weight signs keep odd terms of B_theta only.
    v=norm(theta)**2
    br=np.sqrt(np.expm1(v)/4)
    U=np.hypot(dot(c,theta),o.direction(m,theta))
    plain=br*U
    other=np.sqrt(relu(np.cosh(v)-1))
    even=min(U*np.sqrt(np.sinh(v)/4),np.sqrt(den)*other,min(sd,.5)*other)
    return dict(mu=mu+m6,sd=sd,r=den,linear=k,mean=dmu,quad=p,basic=bound**2/den,
                tangent=core**2/den,finite=(core+plain)**2/den,even=even**2/den)
