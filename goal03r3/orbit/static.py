"""246-dimensional quadratic Gaussian probe only. No transition or film draws."""
import os
for env in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[env]='1'
from itertools import product
import numpy as np
from scipy.fft import fftn, ifftn
from scipy.special import rel_entr
from time import perf_counter

wave = np.array([i for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9])
K = 9*(wave**2).sum(1)
hi = K==45
ix = (wave%13)@np.array([169,13,1])
doubled = (2*wave[hi]%13)@np.array([169,13,1])
assert hi.sum()==24 and len(set(doubled))==24
Q=1+K
q=2+K
h=.001
def norm(x):
    return (abs(x)**2).sum(1)
def dot(x,y):
    return (x.conj()*y).real.sum(1)
def space(x):
    a=np.zeros((len(x),13**3),complex)
    a[:,ix]=x
    return grid(a)
def grid(a):
    return ifftn(a.reshape(-1,13,13,13),norm='forward',axes=(1,2,3)).real.reshape(-1,13**3)
def spec(a):
    return fftn(a.reshape(-1,13,13,13),norm='forward',axes=(1,2,3)).reshape(-1,13**3)
def pair(rng,n):
    a=rng.normal(size=(2*n,123))
    l=(a[:,:61]+1j*a[:,62:])/np.sqrt(2)
    u,v=np.hstack((l,a[:,61:62],l[:,::-1].conj())).reshape(2,n,123)
    return u/np.sqrt(q),(1-h*q)*u/np.sqrt(q)+np.sqrt(2*h)*v
def action(x):
    f=space(x)
    n=spec(f**3)[:,ix]/6
    U=dot(n,x)/4
    g=n+x*Q
    # Average over 12 independent signs of the real shell-45 pairs.
    l=x.copy()
    l[:,hi]=0
    y=space(l)
    d=x[:,hi]
    w=np.zeros((len(x),13**3),complex)
    w[:,0]=norm(d)
    w[:,doubled]=d*d
    a=grid(w)
    r=spec(y**3/6+y*a/2)[:,ix]
    m=spec(y*y+a)
    r[:,hi]=(m[:,:1]*d+m[:,doubled]*d.conj())/2-abs(d)**2*d
    return f,U,g,dot(r,x)/4,r+x*Q
def loggate(x,U,G,y,V,H):
    return U-V+.5*dot(x-y,G+H-Q*(x+y))+h/4*(norm(G)-norm(H))
def probe(x,y):
    f,U,G,W,J=action(x)
    _,V,H,Z,L=action(y)
    A=loggate(x,U,G,y,V,H)
    # H_x-H_y+1/2 <y-x,G+H>. The quadratic contribution cancels.
    A=2*(U-V)+h/2*(norm(G)-norm(H))-A
    Ah=2*(W-Z)+h/2*(norm(J)-norm(L))-loggate(x,W,J,y,Z,L)
    Al=h/4*(norm(q*x)-norm(q*y))
    F=.01*(2*spec(f*space(K*x))[:,ix]-K*spec(f*f)[:,ix])
    F0=F.copy()
    F0[:,61]=0
    ratio=np.exp(.5*norm(x)-U)
    out=[ratio,-(U-W),norm(F0),norm(J-G),dot(F0,J-G),A,Ah,Al]
    for sign in (1,-1):
        d=sign*F+q*x-G
        lp=dot(y-(1-h*q)*x,d)/2-h*norm(d)/4
        out.append(lp)
        for B in (Ah,Al):
            p=np.exp(np.minimum(A,0))
            b=np.clip(np.exp(np.minimum(B,0)),1e-3,1-.0003)
            out.append(h*norm(sign*F0+J-G)/4+np.exp(lp)*(rel_entr(p,b)+rel_entr(1-p,1-b)))
    return np.stack(out,axis=1)
def pilot(n=8192):
    rng=np.random.default_rng(874311)
    t=perf_counter()
    a=np.vstack([probe(*pair(rng,64)) for _ in range(n//64)])
    print('diagnostic nodes, ms/node',len(a),1e3*(perf_counter()-t)/len(a))
    w=a[:,0]/a[:,0].mean()
    columns=[*a.T,(a[:,9]+a[:,12])/2,(a[:,9]-a[:,12])/2,
             (a[:,10]+a[:,13])/2,(a[:,10]-a[:,13])/2]
    for i,b in enumerate(columns):
        print(i,np.mean(w*b),np.mean(w*b**2)**.5,np.quantile(b,[.001,.999]),b.max())
if __name__=='__main__':
    pilot()
