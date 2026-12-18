"""Design-only conditional interaction between the twelve camera signs."""
from pathlib import Path
import sys,time
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'conjugate'))
from pilot import tau,trial,dual,prepare,hidden,np,trials
from fast import ether,st
from functools import lru_cache

@lru_cache(None)
def indices():
    z=st.wave[st.hi][:12]
    ids=np.flatnonzero(st.hi)[:12]
    i,j=np.triu_indices(12,k=1)
    code=lambda f:(f%13)@np.array([169,13,1])
    return ids,i,j,code(z[i]+z[j]),code(z[i]-z[j])

def pair(x):
    a=x.copy()
    a[:,st.hi]=0.
    y=st.spec(st.space(a)**2)
    h,i,j,p,m=indices()
    u=x[:,h[i]];v=x[:,h[j]]
    J=-(u.conj()*(v.conj()*y[:,p]+v*y[:,m])).real
    return J
def norm(A,reps=3):
    _,i,j,_,_=indices()
    m=np.zeros((len(A),12,12))
    m[:,i,j]=m[:,j,i]=abs(A)
    v=np.ones((len(A),12))
    d=[]
    for _ in range(reps):
        q=(m@v[:,:,None])[:,:,0]+1e-12
        d.append(np.max(q/v,1))
        v=q
    return np.min(d,axis=0)
def weights(x,fn):
    data=trials(x,fn)
    u,w,ell,sym=trial(data)
    slope=(ell+tau*sym)/(1+tau)
    v=dual(u,slope,2.3)
    J=pair(x)
    phi=J.sum(1)
    q=np.sum(J**2,1)
    s=norm(J)
    return np.stack((u,w,slope,v),2),np.stack((phi,q,s),1)
def cost(data,para,d,g=1.):
    u,w,slope,v=data.transpose(2,0,1)
    phi,q,s=para.T
    r=np.minimum(g,d/np.maximum(s,1e-20))
    gain=r*phi-r*r*q/(2*(1-d))
    dv=dual(u,slope-gain[:,None]/(1+tau),2.3)-v
    return np.stack(((w*u).mean(1)*r*phi,-(w*u).mean(1)*r*r*q/(2*(1-d)),-(1+tau)*(w*dv).mean(1)),1)
if __name__=='__main__':
    rng=np.random.default_rng(94120038546)
    clean,fn=prepare()
    start=time.time()
    try:a,b=[np.concatenate(v) for v in zip(*(weights(hidden.node(rng,128),fn) for i in range(96)))]
    finally:clean()
    print('time',time.time()-start)
    print('quantiles of phi,q,s',np.quantile(b,[0,.05,.5,.95,1],axis=0))
    for d in (.005,.01,.015,.02,.025,.03,.035,.04,.05,.06,.075):
        z=cost(a,b,d)
        print(d,z.mean(0)/.62,z.sum(1).mean()/.62-.0118*d)

