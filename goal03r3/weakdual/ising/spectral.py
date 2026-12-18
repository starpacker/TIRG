"""Centered independent labels replaced by unit Gaussians."""
from pilot_signs import *
def fit(J,d,total=.065,rounds=4):
    _,i,j,_,_=indices()
    n=len(J)
    z=np.arange(12)
    a=d/(1+d)
    base=np.zeros((n,12,12))
    base[:,i,j]=base[:,j,i]=J*(1-a)
    m=base.copy()
    # Coordinate dual of projection to zero diagonal and upper spectral cap.
    diag=np.zeros((len(J),12))
    for _ in range(rounds):
        m[:,z,z]=diag
        s,Q=np.linalg.eigh(m)
        R=np.sqrt(np.maximum(a-s,0))[:,None,:]*Q
        diag+=np.sum(R*R,2)-a
    # Return diagonal upper cap minus a Gram matrix of prescribed diagonal.
    R=R*np.sqrt(a/np.maximum(a,np.sum(R*R,axis=2)))[:,:,None]
    out=-(R@R.transpose(0,2,1))[:,i,j]
    f=np.sqrt(2*np.sum(out*out,axis=1))
    return out*np.minimum(1,total/np.maximum(1e-10,f))[:,None]
def budget(x,fn):
    arr=fn(x)
    data=trials(x,lambda x:arr)
    u,w,ell,sym=trial(data)
    slope=(ell+tau*sym)/(1+tau)
    v=dual(u,slope,2.3)
    J=pair(x)
    i,j,k,C,L,z,D,Q=ether.tables()
    t0=(x[:,i]*x[:,j]*x[:,k]).real@C[:,16]+L[0,15]*x[:,61].real
    t=np.mean(np.clip(ether.F(np.stack((t0,-t0),1),z[0,15]),.25,8),1)
    ref=np.minimum(1.1,t*np.exp(arr[:,0]-arr[:,4]))
    return np.stack((u,w,slope,v),2),J,ref
def assess(data,b,ref,d):
    u,w,slope,v=data.transpose(2,0,1)
    phi=b.sum(1)
    q=(1+d)*np.sum(b**2,1)/2
    gain=phi-q
    dv=dual(u,slope-gain[:,None]/(1+tau),2.3)-v
    return np.stack((((w*u).mean(1)-ref)*phi,-(w*u).mean(1)*q,-(1+tau)*(w*dv).mean(1)),1)
if __name__=='__main__':
    rng=np.random.default_rng(8390210296)
    clean,fn=prepare()
    start=time.time()
    try:a,b,c=[np.concatenate(v) for v in zip(*(budget(hidden.node(rng,128),fn) for i in range(56)))]
    finally:clean()
    print('time',time.time()-start)
    for d in (.005,.01,.0125,.015,.0175,.02,.025,.03,.035,.04):
        y=fit(b,d)
        z=assess(a,y,c,d)
        print(d,z.mean(0)/.62,z.sum(1).mean()/.62-.0118*d,z.sum(1).std(),np.max(abs(y.sum(1))))

