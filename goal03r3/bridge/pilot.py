"""Static conditional operator integrals. Independent Gaussian blocks, no MH simulation."""
from pathlib import Path
import numpy as np
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'goal03r18'))
from local import space,spec,abc,k
q=k+2.67
h=.001
index=abc[:]
tri=np.array([9,18,45])
def aux(rng,m):
    z=rng.normal(size=(m,123))
    z[:,61]*=np.sqrt(2)
    return np.column_stack((z[:,:61]+1j*z[:,62:],z[:,61],z[:,:61][:,::-1]-1j*z[:,62:][:,::-1]))/np.sqrt(2)
def norm(z):return (z*z.conj()).real.sum(1)
def pair(a,b):return np.roll(a,1,axis=-1)*np.roll(b,-1,axis=-1)
def two(a,b):return pair(a,b)+pair(b,a)
def center(x):
    t=space(x);sq=t*t
    S=norm(x);W=(sq*sq).mean((1,2,3))
    active=.01*(2*spec(t*space(k*x))-k*spec(sq))
    G=(k+1)*x+spec(t*sq)/6
    return t,G,active,np.exp(.835*S-W/24)
def obs(x,y,data):
    # Both blocks are linear Gaussian static auxiliary variables.
    t,G,F,w=data
    s=space(y);d=s-t
    gy=(k+1)*y+spec(s*s*s)/6
    ell=(d**3*(s+t)).mean((1,2,3))/24+h*(norm(G)-norm(gy))/4
    grad=spec((6*t+4*d)*d**2/12-h*space(gy)*s*s/2)-h*(k+1)*gy
    a=np.exp(np.minimum(0,ell))
    z=y-(1-h*q)*x
    X=x[:,index]
    out=[]
    for sig in (1,-1,0):
        b=-G+sig*F
        ratio=np.exp(.5*np.sum((z.conj()*(b+q*x)).real,1)-h*norm(b+q*x)/4)
        direct=b[:,index]
        v=two(X,direct)+h*pair(direct,direct)
        corr=(ratio*(a-1))[:,None,None]
        gradp=(ratio*a*(ell<0))[:,None,None]*grad[:,index]
        U=direct+corr*direct+gradp
        V=v+corr*v+two(gradp,(X+h*direct+y[:,index])/2)
        out.append(np.stack((U,V),axis=1))
    p,m,r=out
    return np.stack(((p+m)/2,(p-m)/2,r),axis=1)
def run(rng,m,n):
    x=aux(rng,m)/np.sqrt(q)
    c=center(x)
    z=sum(obs(x,(1-h*q)*x+np.sqrt(2*h)*aux(rng,m),c) for _ in range(n))/n
    return c[-1],x[:,index],z
def evaluate(w,X,z,c=np.array([-.115,-.195,-.92]),rates=None):
    w=w/sum(w)
    if rates is None:rates=.97*(tri+2.7)
    ru=rates
    rv=ru.sum()-ru-h*pair(ru,ru)
    a=1-h*ru
    b=1-h*rv
    V=pair(X,X)
    D=z[:,:,0].copy();G=z[:,:,1].copy()
    for i in (0,2):
        D[:,i]+=ru*X
        G[:,i]+=rv*V
    def rms(t):return np.sqrt(w@np.mean(abs(t)**2,axis=1))
    print('rates U,V',ru,rv)
    print('single-leg residuals passive, odd drive, difference of even')
    for Y in D,G:print(np.round(np.array([rms(Y[:,i]) for i in (2,1)]+[rms(Y[:,0]-Y[:,2])]),6))
    def summarize(s,t):
        l=(V[:,None]*D*s-X[:,None]*G*t).real.mean(2).sum(2)
        odd,even=l[:,0],l[:,1]
        mean=w@even
        sd=np.sqrt(w@(even-mean)**2)
        r=np.sqrt(w@odd**2)
        return mean,sd,r,mean-.535*r-.289*sd
    shock=(X*V).real.mean(1)[:,0]
    print('base T rms',(w@shock**2)**.5,'gradient T pivot',c@(a**4-b**4)/(4*h))
    print('mean, even sd, odd rms, price')
    for j in range(4):
        print(summarize(c*a**(3-j)*b**j,c*b**(3-j)*a**j))
    # Conditional diagonal kernel needed for the reverse martingale variance.
    def dx(D,G):
        # E | dW / dU and dV |^2 conditional, with X held at common endpoint
        basis=np.zeros((len(D),123),complex)
        for i in range(3):
            Q=two(X,D*c)[:,:,i]-G[:,:,i]*c[i]
            for j,r in enumerate(index[:,i]):basis[:,r]+=Q[:,j]/len(index)
        return np.sqrt(w@norm(basis))
    print('gradient costs',*[dx(D[:,j],G[:,j]) for j in (0,1,2)])
if __name__=='__main__':
    groups,n=map(int,sys.argv[1:3])
    rng=np.random.default_rng(3141166)
    raw=[run(rng,64,n) for _ in range(groups)]
    w,X,z=[np.concatenate(y) for y in zip(*raw)]
    evaluate(w,X,z)
