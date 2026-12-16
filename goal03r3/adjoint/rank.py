"""Candidate temporal rank-one subtraction using the passive innovation split."""
import schur as s
import numpy as np
def weights(R,r,D,beta):
    rho,tau,target=s.optimize(R,r,D,beta)
    k=float(D)/32
    M=np.array([[np.cosh(k),np.sinh(k)],[np.sinh(k),np.cosh(k)]])
    c=np.zeros_like(tau);o=c.copy()
    for i in range(62,-1,-1):
        c[i]=tau[i]+(M@o[i+1] if i<62 else 0)
        if i:o[i]=c[i]*(1+1/rho[i])
    return c,o,tau,rho
def normsq(c,o,tau,eps,lam,z,k0=0,margin=0):
    # M= eps T + sum_i omega_i |x_{i-1}-lambda gamma_i x_i|?
    n=len(lam)
    a=eps*np.tile(tau,(n,1))
    a[:,0]+=k0
    h=c[1:]**2/o[1:]
    a[:,:-1]+=o[1:]
    a[:,1:]+=(lam[:,None]**2-margin)*h
    b=-lam[:,None]*c[1:]
    y=np.tile(z,(n,1))
    for i in range(1,63):
        p=b[:,i-1]/a[:,i-1]
        a[:,i]-=b[:,i-1]*p
        y[:,i]-=y[:,i-1]*p
    assert np.all(a>0)
    return (y*y/a).sum(1)
def exactsq(c,o,tau,eps,lam,z,k):
    d=np.full((len(lam),63),k)
    d[:,1:]=1/(1/k+(1-lam[:,None]**2)/o[1:])
    a=eps*tau+d-c
    a[:,:-1]+=o[1:]+lam[:,None]**2*d[:,1:]
    b=-lam[:,None]*d[:,1:]
    y=np.tile(z,(len(lam),1))
    for i in range(1,63):
        p=b[:,i-1]/a[:,i-1]
        a[:,i]-=b[:,i-1]*p
        y[:,i]-=y[:,i-1]*p
    assert np.all(a>0)
    return (y*y/a).sum(1)
def result(R,r,D,beta,LO):
    c,w,t,rho=weights(R,r,D,beta)
    lam=np.linspace(-1,1,2049)
    for q in range(2):
        v=LO[62::-1]*np.sqrt(beta[q,62::-1])
        v/=np.linalg.norm(v)
        z=v*np.sqrt(t[:,q])
        print('column',q,'g0',c[0,q],'max',np.max(c[:,q]*(1+rho[:,q])))
        out=[]
        for eps in [.005,.015,.03,.05,.08,.12,.2,.3]:
            m=exactsq(c[:,q],w[:,q],t[:,q],eps,lam,z,np.max(c[:,q]*(1+rho[:,q])))
            a=np.argmax(m)
            eta=1/(1+(1-eps)*m[a])
            out.append([eps,lam[a],eta,(1-eta)/(1-eps)])
        print(np.array(out))
if __name__=='__main__':
    B=s.beta0()
    LO=np.load(s.here.parent/'lens/forms.npz')['LO']
    result((.0002,.0008),(4e-6,2e-6),.8,B,LO)
    result((.00014,.0003),(4e-6,2e-6),.8,B,LO)
