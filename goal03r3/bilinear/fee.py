"""Gather the exact coefficients of K-I, after interpolation, including exterior fixed factors."""
from candidate import *
from collections import defaultdict
from itertools import product
from functools import lru_cache
def choice():
    R,A,B,Y,Z=compare()
    _,e,o=sums(np.load(Path(__file__).with_name('many.npz'))['z'])
    G=(Y@Y.T+Z@Z.T)*.05**2+1.e-18*(.03**2*e+.05**2*o)+np.eye(15)*1.e-25
    y=np.linalg.solve(G,A.sum(1))
    y/=np.linalg.norm(y)
    return y
def select():
    p=Path(__file__).with_name('target.txt')
    y=np.loadtxt(p)/1e10
    return y
@lru_cache(None)
def interior(u):
    z=Counter(u)
    out=[]
    for m in product(*(range(v+1) for v in z.values())):
        key=tuple(x for x,i in zip(z,m) for _ in range(i))
        mul=1
        for v,i in zip(z.values(),m):mul*=comb(v,i)
        out.append((key,mul))
    return out
def columns(R,joint):
    A=(4*both[:,None,:]>np.arange(16)[None,:,None])@np.array([6,3,1,1])
    prefix=np.column_stack([np.ones(len(A)),lam[11-A].cumprod(1)[:,:-1]])
    suffix=np.column_stack([lam[A[:,::-1]].cumprod(1)[:,::-1][:,1:],np.ones(len(A))])
    # First merge all assignments sharing the exact same sequence of middle sets.
    W=np.r_[R,-R]
    raw=defaultdict(lambda:np.zeros(16))
    for i,row in enumerate(A.tolist()):
        for s in range(12):
            u=11-row[s]
            if not u:continue
            for r in range(4*(s//4+1),16):
                v=row[r]
                if not v:break
                raw[u,v,tuple(row[s+1:r])][s]+=W[i]*prefix[i,s]*suffix[i,r]
    combined=defaultdict(lambda:np.zeros(16))
    for (u,v,t),p in raw.items():
        for key,w in interior(t):combined[u,v,key]+=w*p
    for (u,v),y in zip(np.array(pairs)[keep],joint):
        combined[u,v,()][7]-=y
        combined[v,u,()][7]+=y
    val=np.zeros((16,16))
    co=np.array([[comb(i,j) for j in range(16)] for i in range(16)])
    for (u,v,key),c in combined.items():
        val[:,len(key)]+=np.abs(c@co)
    print('exact sequence and subset words counts',len(raw),len(combined))
    return val
def quote(y):
    R=map_weights()
    w=R@y
    C=covariance(.94,np.full(10,.001))
    print('target',y)
    print('L1 and calibration rms',abs(w).sum(),np.sqrt(w@C@w))
    raw=np.load(Path(__file__).with_name('trial.npz'))['z']
    z=raw[:,1:].reshape(len(raw),2,15)@y
    omega=raw[:,0]/raw[:,0].sum()
    mean=omega@z
    print('mean static, correction, total, se',mean,mean.sum(),np.sqrt((omega**2)@(z.sum(1)-mean.sum())**2))
    V=columns(w,y)
    assert V[:1,:3].max()<1e-8 and V[1,:2].max()<1e-8 and V[2,0]<1e-8
    v=np.array([sum(V[i,l-i] for i in range(l+1)) for l in range(15)])
    print('coefficient charges by total degree',v)
    print('cubic split e=0,1,2,3',[V[i,3-i] for i in range(4)])
    ix=np.arange(16)
    mask=(ix[:,None]+ix[None,:]>=3)
    for a,b in [(.02,.02),(.02,.04),(.02,.08),(.04,.04),(.04,.08),(.06,.06),(.08,.08),(.1,.1)]:
        fee=(V*mask*(a**ix[:,None])*(b**ix[None,:])).sum()
        print('radii',a,b,'price',fee,'critical unit',mean.sum()/fee)
if __name__=='__main__':
    assert np.linalg.norm(choice()-select())<1.e-7
    quote(select())
