"""Small deterministic sizes of the signed physical tensors; no draws."""
import itertools as it
from collections import Counter
import numpy as np
m=2.974
waves=[k for k in it.product(range(-3,4),repeat=3)if sum(i*i for i in k)<=9]
axes=[(1,0,0),(1,1,0),(1,2,0)]
vis=axes+[tuple(-x for x in k)for k in axes]
I={k:i for i,k in enumerate(waves)}
K=np.array([9*sum(i*i for i in k)for k in waves])
q=K+m
ind=np.array([I[t]for t in vis])
def comp(k,i):return tuple(r-s for r,s in zip(k,i))
def kernels(arm):
    H=np.zeros((6,123,123));T=np.zeros((6,123,123,123))
    for k,t in enumerate(vis):
        Kt=K[I[t]]
        for i,a in enumerate(waves):
            b=comp(t,a)
            if b in I and (a not in vis or b not in vis):
                j=I[b]
                d=.01*(K[i]+K[j]-Kt)-.412
                if arm<0:d-=.04*((K[i]-Kt)*q[i]+(K[j]-Kt)*q[j])/(Kt+m+q[i]+q[j])
                H[k,i,j]=d/(q[i]*q[j])**.5
            for j,u in enumerate(waves):
                v=comp(b,u)
                if v in I and (a not in vis or u not in vis or v not in vis):
                    l=I[v]
                    T[k,i,j,l]=-.1666666666666667/(q[i]*q[j]*q[l])**.5
    return H,T
if __name__=='__main__':
    for s in (1,-1):
        H,T=kernels(s)
        print(s,'Cubic',np.sqrt((T*T).sum((1,2,3))),'quad',np.sqrt((H*H).sum((1,2))),'jac',np.sqrt((18*T*T).sum((1,2,3))+(4*H*H).sum((1,2))),flush=True)
        print('C op j+output',np.linalg.norm(T.reshape(6*123,-1),ord=2),flush=True)
        x=(9*T*T).sum(axis=(0,1,2));print('Hess fluct',np.sqrt(x.sum()),np.sqrt(x.max()),x[61]**.5)
        del T,H
