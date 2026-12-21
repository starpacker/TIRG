"""OU comparison energy on the kernel of the true generator constraints."""
import sys
from pathlib import Path
dest0=Path(__file__).resolve().parent
sys.path.insert(0,str(dest0.parent/'cubic_control'))
from quick import *
import numpy as np
assert __debug__
def states(R):
    assert R<180
    band={h for h in range(123) if h!=Z and q[h]<R*500}
    def rec(U,total,p,start):
        if p==0:
            for i in range(1 if not U else 0,70):
                if total+i*q[Z]>=500*R:break
                H=canon(U+bytes([Z])*i)
                yield H
        for k0 in band:
            if k0<start:continue
            m=total+q[k0]
            if m>=500*R:continue
            pp=p+w[k0]
            if pp:
                x=(pp+32)%64-32
                y=((pp-x)//64+32)%64-32
                z=((pp-x)//64-y)//64
                if m+q[Z]+4500*(abs(x)+abs(y)+abs(z))>=500*R:continue
            yield from rec(U+bytes([k0]),m,pp,k0)
    return sorted(set(rec(b'',0,0,0)),key=lambda x:(rate(x),x))
def raw(cols):
    d=defaultdict(list)
    for i,H in enumerate(cols):
        for U,v in column(H).items():
            if v:d[U].append((i,v))
    return d
def normal(U):
    return F(mul(U)*500**len(U),orbit(U)*prod(q[k] for k in U))
def pilot(cols,Rlist):
    from scipy.sparse import coo_matrix
    import scipy.linalg as la
    data=raw(cols)
    n=len(cols)
    keys=list(data)
    r=np.asarray([rate(u)/500 for u in keys])
    weights=np.sqrt([float(normal(u)) for u in cols])
    ii=[];jj=[];xx=[]
    for i,U in enumerate(keys):
        t=float(normal(U))**.5
        for k,v in data[U]:
            ii.append(i);jj.append(k);xx.append(v/B*t/weights[k])
    M=coo_matrix((xx,(ii,jj)),shape=(len(data),n)).tocsr()
    b=M[keys.index(b'')].toarray().ravel()
    print(n,len(data),flush=True)
    for R in Rlist:
        if min(abs(r-R))<1e-6:continue
        off=1/(r-R)
        off[r==0]=0
        G=(M.T@M.multiply(off[:,None])).toarray()
        eig=la.eigh(G,eigvals_only=True)
        n0=len(states(R))
        h=-b@la.solve(G,b)/R
        print(R,n0,sum(eig<-1e-6),round(1+h,6),round(eig[n0-1],4),flush=True)
if __name__=='__main__':
    top=int(sys.argv[1]) if len(sys.argv)>1 else 57
    K=states(top)
    print(len(K),flush=True)
    pilot(K,list(range(4,top+1,2)))
