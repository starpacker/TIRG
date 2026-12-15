"""Exploratory diagnostic only. Single Gaussian fields."""
from price import np,di,hs as h,q,k,gsample
A=h.unique
roots=[9,18,45]
groups=[np.flatnonzero(k[A]==r) for r in roots]
def metrics(x):
    x2=h.conv@np.outer(x,x).ravel()
    X=h.mul(x)[A]
    sq=x2[h.diff[A]]
    F=(q[A]-1-k[A])*x[A]-(sq@x)/6+.01*(2*(X@(k*x))-k[A]*x2[h.contact[A]])
    G=(-.5*sq+h.grad[A]*X)
    G[np.arange(len(A)),A]+=2.974-1
    G=G/np.sqrt(q)
    D=np.sqrt((np.sum(abs(G)**2,axis=1)+abs(np.sum(G*G[:,::-1],axis=1)))/2)
    return np.array([[np.mean(abs(x[A[s]])**8)**(1/8),np.mean(abs(F[s])**(8/3))**(3/8),np.mean(D[s]**(8/3))**(3/8)] for s in groups])
if __name__=='__main__':
    rng=np.random.default_rng(1364)
    M=np.stack([metrics(gsample(rng)) for _ in range(4096)])
    p=np.array([8,8/3,8/3])
    print((np.mean(M**p,axis=0))**(1/p))
    print('max',M.max(0))
    print('sample',M[0])
    print('q4',np.sum(1/q**2))

