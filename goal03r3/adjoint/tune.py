from rank import *
def tune(c,o,tau,l,k,eps):
    lam=np.linspace(-1.,1.,161)
    d=np.full((len(lam),63),k)
    d[:,1:]=1/(1/k+(1-lam[:,None]**2)/o[1:])
    a=eps*tau+d-c
    a[:,:-1]+=o[1:]+lam[:,None]**2*d[:,1:]
    b=-lam[:,None]*d[:,1:]
    mat=np.zeros((len(lam),63,63));idx=np.arange(63)
    mat[:,idx,idx]=a
    mat[:,idx[:-1],idx[1:]]=b
    mat[:,idx[1:],idx[:-1]]=b
    K=np.eye(63)+(1-eps)*np.sqrt(np.outer(tau,tau))*np.linalg.inv(mat)
    # mirror descent
    w=np.ones(len(lam))/len(lam)
    for i in range(150):
        z=np.linalg.solve(np.einsum('i,ijk->jk',w,K),l)
        price=np.einsum('j,ijk,k->i',z,K,z)
        w*=price/(z@l)
        w/=w.sum()
    v=z/np.linalg.norm(z)
    sp=v*np.sqrt(tau)
    m=exactsq(c,o,tau,eps,np.linspace(-1,1,1001),sp,k)
    eta=1/(1+(1-eps)*m.max())
    return v,eta,(1-eta*(l@v)**2)/(1-eps)
if __name__=='__main__':
    B=s.beta0()
    LO=np.load(s.here.parent/'lens/forms.npz')['LO']
    R,r,D=(.0002,.0008),(4e-6,2e-6),.8
    c,w,t,rho=weights(R,r,D,B)
    for q in range(2):
        l=LO[62::-1]*np.sqrt(B[q,62::-1])
        l/=np.linalg.norm(l)
        par=(c[:,q],w[:,q],t[:,q],l,np.max(c[:,q]*(1+rho[:,q])))
        for eps in [.01,.05,.1,.2,.3,.4]:
            v,eta,loss=tune(*par,eps)
            print(q,eps,eta,v@l,loss)
