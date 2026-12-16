"""Centered calendar and ordered interior moment constraints."""
from commute import *
from collections import defaultdict,Counter
from math import comb
from calibration import clock,response,covariance
def layout():
    out=defaultdict(lambda:np.zeros(186))
    legs=both*4
    A=(legs[:,None,:]>np.arange(16)[None,:,None])@np.array([6,3,1,1])
    prefix=np.column_stack([np.ones(len(A)),lam[11-A].cumprod(1)[:,:-1]])
    suffix=np.column_stack([lam[A[:,::-1]].cumprod(1)[:,::-1][:,1:],np.ones(len(A))])
    for i,row in enumerate(A.tolist()):
        b=i%186
        for s in range(12):
            j=11-row[s]
            if j==0:continue
            for r in range(4*(1+s//4),16):
                k=row[r]
                if k==0:break
                z=prefix[i,s]*suffix[i,r]*(1 if i<186 else -1)
                c=Counter(row[s+1:r])
                out[0,j,k,()][b]+=z
                out[1,j,k,()][b]+=z*(s-7)
                out[2,j,k,()][b]+=z*(s-7)*(s-8)/2
                for p,h in c.items():
                    out[0,j,k,(p,)][b]+=z*h
                    out[1,j,k,(p,)][b]+=z*h*(s-7)
                    if h>1:out[0,j,k,(p,p)][b]+=z*h*(h-1)/2
                    for l,v in c.items():
                        if l<p:out[0,j,k,(p,l)][b]+=z*h*v
    return out
def tensor(out):
    Y=np.stack([out[0,t,s,()] for t,s in pairs])
    assert abs(project().T@(Y.T-coefficients().sum((1,2)))).max()<1.e-11
    return Y[keep]
def report():
    out=layout()
    print('number of rows',Counter(i+len(r) for i,t,s,r in out))
    Y=tensor(out)
    C=covariance(.94,np.full(10,.001))
    prob,t=clock(.94)
    sig=response(prob,t)
    L=np.linalg.cholesky(C)
    Z=project()
    M=np.linalg.cholesky(Z.T@C@Z)
    W=Z@np.linalg.inv(M.T)
    print('WHITEN',abs(W.T@C@W-np.eye(164)).max())
    for d in range(3):
        B=np.stack([x for (i,u,v,r),x in out.items() if 0<i+len(r)<=d] or [np.zeros(186)])
        D=B@W
        val=np.linalg.norm(D,axis=1)
        D=D[val>1e-6]/val[val>1e-6,None]
        U,s,V=np.linalg.svd(D,full_matrices=True)
        n=(s>1e-9).sum()
        R=W@V[n:].T
        A=Y@R
        E,X,P=np.linalg.svd(A,full_matrices=False)
        print('order',d,'rank',n,'remaining range singular values',X)
        for y in opt():
            if len(X)==0:continue
            w=R@np.linalg.pinv(A,rcond=1.e-9)@y
            print('relative error, sd, response, l1, calendar cost',np.linalg.norm(Y@w-y),
                   np.sqrt(w@C@w),sig@w,np.sum(abs(w)),np.max(abs(B@w)))
if __name__=='__main__':report()
