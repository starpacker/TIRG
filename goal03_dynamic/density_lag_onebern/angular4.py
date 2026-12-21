"""A fourth-moment envelope exploiting the primitive camera momentum."""
from pricing import *
from itertools import combinations_with_replacement
from math import comb
from functools import cache
@cache
def profiles(d,y=1):
    rows=[];M=3*d
    for H in combinations_with_replacement(range(-3,4),d):
        if sum(H)!=y:continue
        a=np.zeros((d+1,2*M+1));a[0,M]=1
        for j,t in enumerate(H):
            a[1:j+2]+=np.roll(a[:j+1],t,axis=1)
        rows.append(a)
    return np.stack(rows)
@cache
def envelope(D):
    # C[d,r] contains the projected sum distribution on r among d slots.
    P={}
    for d in range(1,D+1):
        a=profiles(d)
        for r in range(d+1):
            t=a[:,r,3*(d-r):3*(d+r)+1]/comb(d,r)
            assert np.max(abs(t.sum(axis=1)-1))<1e-13
            P[d,r]=np.unique(t,axis=0)
    C=np.zeros((D+1,D+1,2*D+1));coef=np.zeros((D+1,D+1,D+1))
    for d in range(1,D+1):
        for e in range(1,d+1):
            for r in range(min(d,e)+1):
                n=d+e-2*r
                t=P[d,r];u=P[e,r][:,::-1]
                c=max(np.max(t[j:j+256]@u.T)for j in range(0,len(t),256))
                x=comb(d,r)*comb(e,r)*factorial(r)*sqrt(c*factorial(n)/factorial(d)/factorial(e))
                C[e,d,n]=C[d,e,n]=x
                coef[d,e,r]=coef[e,d,r]=c
    return C,coef
def narrow(E,p):
    C,_=envelope(len(E)-1)
    plain=lag.circular(E,p)
    if p==2:return plain
    t=min(1.,2-4/p)
    alpha=(p-1)/3 if p>=4 else 3**(t-1)
    U=np.sqrt(E*(alpha**np.arange(len(E)))[:,None])
    q=np.einsum('ijt,in,jn->tn',C,U,U,optimize=True)
    v=((q*q).sum(axis=0))**.25
    if p<4:v=v**t*np.sqrt((3.**(np.arange(len(E))*t))@E)**(1-t)
    return np.minimum(v,plain)
if __name__=='__main__':
    data=np.load(hereb/'angles16.npz')
    C,K=envelope(11)
    for k in range(2,12):print(k,K[k,k,:k+1],flush=True)
    for s,U in data.items():
        E=U.reshape(12,-1)**2
        q=lag.circular(E,4);u=narrow(E,4)
        print(s,q.sum(),u.sum(),u.sum()/q.sum())
