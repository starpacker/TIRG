"""Propose a dense temporal multiplier. Verification is external."""
from pathlib import Path
import sys,time,os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
frozen=here.parents[1]/'adjoint/beta.npz'
n=63
I=np.eye(n)
E=I[:,1:]
T=I[:,:-1]
S=E@T.T
with np.load(frozen) as raw:
    assert str(raw['D'])=='.9'
    B0=raw['beta'][:,62::-1];b=raw['b'][:,62::-1]
    k0=raw['k'];m0=raw['m'];omega=raw['omega'][1:].T
B=B0[:,None]*I[None]-np.einsum('qi,qj->qij',b,b)
G=np.linalg.inv(B)/m0[:,None,None]
U0=np.array([I,I])
Q=np.linalg.inv(np.linalg.cholesky(G))
W0=I[None,:-1,:-1]*omega[:,None]
c=np.cosh(.9/32)-1
s=np.sinh(.9/32)
N=np.array([[c,s],[s,c]])
R=np.array([.15,.26])**2
V=np.array([2.,.94])**2
def loss(k,m):
    return ((k@R)*(m@V)/(k0@R)/(m0@V))**.5
def matrices(k,w,nu,lam,details=False):
    lam=np.asarray(lam)[:,None,None]
    H=I-lam*S
    d2=1-lam**2
    out=[]
    for q in range(2):
        x=k[q]
        W=w[q]
        A=c*W+s*w[1-q]
        F=np.linalg.solve(W+d2*x*np.eye(n-1),np.broadcast_to(W,(len(lam),n-1,n-1)))
        y=H[:,1:]@Q[q].T
        left=(F@y)
        D=x*(y.transpose(0,2,1)@left)+x*np.outer(Q[q,:,0],Q[q,:,0])[None]-Q[q,:,:-1]@A@Q[q,:,:-1].T
        D-=nu[q]*U0[q]
        if details:out.append((D,y,left))
        else:out.append(D)
    return out
def peak(k,W,nu,steps=2001):
    lam=np.linspace(-1,1,steps)
    rows=np.concatenate([np.array([np.linalg.eigvalsh(d)[:,0] for d in matrices(k,W,nu,z)]) for z in np.array_split(lam,max(1,steps//50))],axis=1)
    values=[]
    for q in range(2):
        f=rows[q]
        ix=np.flatnonzero((f<=np.r_[np.inf,f[:-1]]) & (f<=np.r_[f[1:],np.inf]))
        ix=ix[np.argsort(f[ix])[:8]]
        print('peaks',q,*[(round(float(lam[i]),6),round(float(f[i]),6)) for i in ix])
        values.append((lam[ix],f[ix]))
    return values
if __name__=='__main__':
    peak(k0,W0,np.ones(2),401)


def matview(x):
    scale=np.sqrt(omega)
    nw=x[4:].reshape(2,62,62)
    L=np.eye(62)[None]+.25*(nw+nw.transpose(0,2,1))
    L=L*scale[:,:,None]
    return k0*x[:2],L@L.transpose(0,2,1),x[2:4],L
def origin():
    return np.r_[np.ones(4),np.zeros((2,62,62)).ravel()]
def fg(x,lam,eps=.01,punish=3.):
    k,W,nu,L=matview(x)
    D=matrices(k,W,nu,lam,True)
    e,z=np.linalg.eigh(np.array([q[0] for q in D]))
    top=-e/eps
    area=np.logaddexp(logsumexp(top),0.)
    weight=punish*np.exp(top-area)
    price=k@R/(k0@R)+(m0/nu)@V/(m0@V)
    a=k0*R/(k0@R)
    r=-m0*V/(m0@V)/nu**2
    gw=np.zeros_like(W)
    for q in range(2):
        l,j=np.nonzero(weight[q]>1e-14)
        if not len(l):continue
        f=z[q,l,:,j]*np.sqrt(weight[q,l,j])[:,None]
        y=np.einsum('ijk,ik->ij',D[q][1][l],f)
        h=np.einsum('ijk,ik->ij',D[q][2][l],f)
        p=f@Q[q]
        a[q]-=k0[q]*((h*h).sum()+(p[:,0]@p[:,0]))
        r[q]+=np.sum(f*(f@U0[q]))
        g=(y-h)/np.sqrt(np.maximum(1e-20,1-lam[l,None]**2))
        g[abs(lam[l])==1]=0.
        t=p[:,:-1].T@p[:,:-1]
        gw[q]+=c*t-g.T@g
        gw[1-q]+=s*t
    gl=((gw@L)*np.sqrt(omega)[:,:,None])*.5
    grad=np.r_[a,r,(gl+gl.transpose(0,2,1)).ravel()]
    return price+area*eps*punish,grad
def bench():
    lam=np.array([-1.,-.95,-.86,-.3,.03,.3,.74,.86,.88,.9,.92,.95,.98,.99,1.])
    rng=np.random.default_rng(341)
    x=origin()+rng.normal(size=4+2*62**2)*.002
    t=time.perf_counter()
    v,g=fg(x,lam)
    print('loss, millis',v,(time.perf_counter()-t)*1000)
    print('derivatives k,m,W',g[:4],np.linalg.norm(g[4:]),np.abs(g[4:]).max())
    for z in (g/np.linalg.norm(g),rng.normal(size=len(g))):
        exact=g@z
        val=(fg(x+1e-7*z,lam)[0]-fg(x-1e-7*z,lam)[0])/2e-7
        print('gradient',exact,val)
def step(x,lam,eps,niter,punish=3.):
    t=time.perf_counter()
    bounds=[(.2,3)]*4+[(None,None)]*(len(x)-4)
    z=minimize(fg,x,args=(np.asarray(lam),eps,punish),method='L-BFGS-B',jac=True,bounds=bounds,
        options=dict(maxiter=niter,gtol=1e-9,ftol=1e-13,maxcor=15))
    k,W,nu,L=matview(z.x)
    print('step',len(lam),eps,'n',z.nit,'time',round(time.perf_counter()-t,3),'loss',loss(k,m0/nu),'pars',z.x[:4],flush=True)
    return z.x
def pilot():
    lam=np.array([-1.,-.95,-.86,-.3,.03,.3,.74,.86,.88,.9,.92,.95,.98,.99,1.])
    x=origin()
    for eps in [.04,.005]:
        x=step(x,lam,eps,60)
        k,W,nu,L=matview(x)
        print('W',np.linalg.eigvalsh(W)[:,0])
        peak(k,W,nu,201)
if __name__=='__main__' and 'pilot' in sys.argv:bench();pilot()


def dense(save=False):
    base=np.array([-1,-.995,-.985,-.975,-.95,-.9,-.82,-.75,-.6,-.25,0,.3,.6,.8,.9,.95,.97,.98,.99,.997,1.])
    x=origin();lam=base
    for istep,(eps,niters) in enumerate(((.015,120),(.005,190),(.0015,280),(.0004,300))):
        x=step(x,lam,eps,niters)
        k,W,nu,L=matview(x)
        modes=peak(k,W,nu,401)
        new=[]
        shift=[]
        for j,(v,w) in enumerate(modes):
            new.extend(v[w<.1])
            shift.append(w[0]-.003)
        val=nu+shift
        print('fine loss',loss(k,m0/val),'k',k,'m',m0/val,'min W',np.linalg.eigvalsh(W)[:,0],flush=True)
        if min(val)>.4 and save:
            np.savez(here/f'candidate{istep}.npz',x=x,k=k,m=m0/val,W=W)
        lam=np.unique(np.r_[lam,new])
if __name__=='__main__' and 'dense' in sys.argv:dense(True)
