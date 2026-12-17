"""Pilot only. No physical proposals or confirmation."""
from pathlib import Path
import sys,os,time
base=Path(__file__).resolve().parents[2]
for d in ('weakdual','bridge'):sys.path.insert(0,str(base/d))
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import numpy as np,lensweak as weak, force
def field(rng,m):
    z=rng.normal(size=(m,123))
    x=np.column_stack((z[:,:61]+1j*z[:,62:],z[:,61]*np.sqrt(2),z[:,:61][:,::-1]-1j*z[:,62:][:,::-1]))
    return x/np.sqrt(2*(force.K+2))
def data(x,fn):
    U,_,_,G,*_=fn(x,x)
    R=(abs(x)**2).sum(1)
    W=np.exp(.5*R-U)
    # time 48
    i,j,k,C,L,z,D,Q=weak.tables()
    c,l,z,d=C[:,15],L[15],z[15],D[:,15]
    phi=(x[:,i]*x[:,j]*x[:,k]).real@c+x[:,61].real*l
    phi2=(abs(x)**2-1/Q)@d
    der0=i==61
    der1=j==61
    der2=k==61
    # every zero-mode triad is a pair of opposite momenta
    der=(abs(x)**2)@(np.bincount(j[der0],weights=c[der0],minlength=123)+np.bincount(i[der1],weights=c[der1],minlength=123)+np.bincount(i[der2],weights=c[der2],minlength=123))+l
    c0=float(c[der0 & der1 & der2][0])
    return W,R,x[:,61].real,G[:,61].real,phi,phi2,der,c0,z,d[61]
def pair(data,k):
    W,R,X,G,phi,phi2,der,c0,z,d=data
    a=2.28/2.68*(1-.99732**k)
    def one(s):
        b=a*s
        A=np.exp(-b*(G+b*((1+R/2)/2+b*(X/6+b/24))))
        u=s*(phi+b*(der+c0*b*(3*X+b)))
        p=phi2+b*(2*X+b)*d
        w=1+u+.5*(u*u-z)+u*(u*u-3*z)/6+(u**4-6*z*u*u+3*z*z)/24+p
        return A,A*w
    rp,f=one(1);rm,g=one(-1)
    return W,(rp+rm)/2,(rp-rm)/(rp+rm),(f+g)/2,(f-g)/2
def direct(e,t,b,z):
    D=t*t/(1-.4*t*t)
    return b*D+z*D*D
def envelope(data,tau=1.4,L=1.15,T=1.6,b=.007,z=.04,rc=.58,verbose=False):
    W,A,m,v,o=data
    lam=1/np.expm1(L)
    aa=1+lam
    p=lam*np.cosh(T)
    w=np.sqrt(1+2*lam+p*p)-p
    # sup_{0<=e<=rc} C(e) + f(1) - tau(e-v)^2/A.
    h=tau/A
    high=direct(1,1,b,z)
    x=np.linspace(0,rc,157)
    d=((-w*np.sqrt(x)+np.sqrt(w*w*x+4*lam*aa))/(2*lam))**2
    t=np.minimum(-np.log(np.maximum(1e-100,x)),-np.log(d)+2*np.log(aa/(lam+w*np.sqrt(x/d)))+(d-x)*lam/aa)+x-1
    small=np.max(t[:-1]+high-h[:,None]*np.maximum(v[:,None]-x[1:],0)**2,axis=1)
    # healthy case
    vt=np.clip(o/np.maximum(.0001,v),-1,1)
    f=direct(v,vt,b,z)
    fp=(b+2*z*vt**2/(1-.4*vt**2))*2*abs(vt)/(1-.4*vt**2)**2
    hh=(high-f-fp*(1-abs(vt)))/np.maximum(1e-12,(1-abs(vt))**2)
    # independent max with C<=a(e-1)^2
    a=(rc-1-np.log(rc))/(rc-1)**2
    k=h/(1-m*m)
    s=h-a+k*(vt-m)**2
    c=abs(k*(vt-m))
    d=k-hh/rc**2
    det=s*d-c*c
    p1=a*abs(v-1)
    p2=fp/(2*rc)
    pay=a*(v-1)**2+f+(d*p1*p1+2*c*p1*p2+s*p2*p2)/np.maximum(det,1e-12)
    ok=(s>0)&(d>0)&(det>1e-6)&(v>.001)&(abs(vt)<.98)
    other=np.where(h>a+.00001, a*(v-1)**2*h/np.maximum(h-a,1e-8)+high,v+high+1/(4*h))
    mid=np.where(ok,np.minimum(pay,other),other)
    worst=W*np.maximum(small,mid)
    if verbose:print('variance / odd2,4 / min max ht',np.mean((v-1)**2*W),np.mean(vt**2*W),np.mean(vt**4*W),small.max(),np.min(det),'high',(~ok).sum())
    return np.stack([worst,W*small,W*mid],1)
def pilot(n=1024):
    rng=np.random.default_rng(1533171)
    meta,fn=force.prepare()
    tic=time.perf_counter()
    test=[data(field(rng,128),fn) for _ in range(n//128)]
    raw=[np.concatenate(u) if hasattr(u[0],'ndim') and u[0].ndim else u[0] for u in zip(*test)]
    print('seconds',time.perf_counter()-tic)
    for k in [20,25,30,35]:
        r=pair(raw,k)
        for tau,L,T in [(1.3,1.,1.6),(1.45,1.12,1.65),(1.5,1.24,1.7),(1.8,1.4,1.8)]:
            s=envelope(r,tau,L,T,b=.007,z=.036,verbose=tau==1.3)
            print(k,tau,L,'upper max hit fraction',*[round(v,7) for v in (s.mean(0)[0]/1.273,s[:,0].max(),np.mean(s[:,1]>s[:,2]))])
if __name__=='__main__':pilot(int(sys.argv[1]))
