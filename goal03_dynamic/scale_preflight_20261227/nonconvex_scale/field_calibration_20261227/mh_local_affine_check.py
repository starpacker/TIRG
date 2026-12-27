"""Deterministic exact R3 Fourier transition evaluations on fixed bridge fibers.
No physical trajectories or new observations; checks local polynomial identity."""
import numpy as np
from itertools import product
R=3;n=13;h=.001;g=.02
wave=np.array([v for v in product(range(-3,4),repeat=3)if np.dot(v,v)<=9]);K=9*(wave*wave).sum(1);idx={tuple(v):i for i,v in enumerate(wave)}
assert len(wave)==123
cells=tuple((wave[:,j]%n)for j in range(3));N=n**3
def field(x):
    a=np.zeros((n,n,n),complex);a[cells]=x
    return np.fft.ifftn(a).real*N
def restrict(x):return (np.fft.fftn(x)/N)[cells]
def model(x):
    f=field(x);grad=[field(3j*wave[:,j]*x)for j in range(3)]
    V=.5*np.sum((K+1)*abs(x)**2)+np.mean(f**4)/24
    G=(K+1)*x+restrict(f**3)/6
    F=g*restrict(sum(z*z for z in grad))
    return V,G,F
def data(x,active):
    V,G,F=model(x);mean=x-h*G+(h*F if active else 0);return V,mean
def logq(mean,y):return -np.sum(abs(y-mean)**2)/(4*h)
def logk(x,y):
    V,m0=data(x,False);W,n0=data(y,False);_,m=data(x,True)
    gate=min(0,V-W+logq(n0,x)-logq(m0,y))
    return logq(m,y)+gate
def state(scale,phase):
    a=np.zeros(123,complex)
    a[idx[(0,0,0)]]=scale*.12
    for j,v in enumerate(wave):
        vv=tuple(v)
        if j<=61:continue
        r=scale*(.03+(.003*(j%5)))/np.sqrt(1+K[j])
        a[j]=r*np.exp(1j*(phase+.47*j));a[idx[tuple(-v)]]=np.conj(a[j])
    return a
a=state(.8,.2);b=state(1.45,-.3);x=state(1.2,.7)
for wave3 in [(1,2,0),(2,1,0)]:
    ix=idx[wave3];iy=idx[tuple(-np.array(wave3))]
    rows=[];f=[];exact_curvature=g*K[ix]*(b[idx[(0,0,0)]]-a[idx[(0,0,0)]]).real
    for u,v in product(np.linspace(-.12,.12,7),repeat=2):
        y=x.copy();y[ix]=(u+1j*v)/np.sqrt(2);y[iy]=np.conj(y[ix])
        # Forward-to-reverse log ratio of two accepted transitions.
        val=logk(a,y)+logk(y,b)-logk(b,y)-logk(y,a)
        rows.append([1,u,v,u*u/2,u*v,v*v/2]);f.append(val)
    M=np.array(rows);coef=np.linalg.lstsq(M,f,rcond=None)[0];err=max(abs(M@coef-f))
    assert err<2e-10 and abs(coef[3]-exact_curvature)<2e-10 and abs(coef[5]-exact_curvature)<2e-10 and abs(coef[4])<2e-10
    print('wave',wave3,'expected Hessian',exact_curvature,'fit',coef[3:],'max residual',err)
