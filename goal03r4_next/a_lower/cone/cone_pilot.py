"""Exploratory only. Independent unit-sphere directions, no physical state draws."""
import numpy as np
from scipy.special import ndtr,ndtri,gammaincc
from scipy.stats import beta
from itertools import product
def make(c=2.):
    P=np.array([x for x in product(range(-3,4),repeat=3) if np.dot(x,x)<=9])
    K=9*(P*P).sum(-1)
    assert len(K)==123 and K[61]==0
    p=P[:,None,:]-P
    lookup={tuple(v):i for i,v in enumerate(P)}
    ii=np.array([lookup.get(tuple(u),61) for u in p.reshape(-1,3)]).reshape(123,123)
    m= -9*(P*p).sum(-1) / np.sqrt((K[None]+c)*(K[ii]+c))
    m[ii==61]=0
    m[61,:]=0
    return P,K,ii,m
def row(x,ii,m,K,c=2.,diag=False):
    z=(x[:,:61]+1j*x[:,61:122])/np.sqrt(2.)
    p=np.column_stack([z,x[:,-1],np.conj(z[:,::-1])])
    u=p*(1/np.linalg.norm(p,axis=1))[:,None]
    A=u[:,ii]*m
    v=(A@u[:,:,None])[:,:,0]
    b=(A.conj().transpose(0,2,1)@v[:,:,None])[:,:,0]
    h=np.linalg.norm(v,axis=1)
    l=np.linalg.norm(b-h[:,None]**2*u,axis=1)
    a=np.sum(abs(u)**2*(K/(K+c))[None],axis=1)
    r=np.linalg.norm(A,ord=2,axis=(1,2)) if diag else np.full(len(a),1.5)
    return np.stack([a,h,l,r],1)
def main():
    P,K,ii,m=make()
    rng=np.random.default_rng(193)
    u=np.vstack([row(rng.normal(size=(32,123)),ii,m,K) for _ in range(1500)])
    print('typical',u.mean(0))
    print('h top',u[np.argsort(-u[:,1])[:5]])
    print('a,h,l,r SVD',np.sort(row(rng.normal(size=(64,123)),ii,m,K,diag=True),axis=0)[::8])
if __name__=='__main__':main()
