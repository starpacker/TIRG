"""Static identification of the residual direction. No inference on fitted rows."""
import right as r
from odd import *
times=np.array([0,8,15,16,32,48,63])
sh=np.unique(K)
def group(x):
    return (np.array([norm(x[:,K==k])/(K==k).sum() for k in sh]).T*(sh+q[61])-1)*np.sqrt(np.array([(K==k).sum()/2 for k in sh]))
def features(x,d):
    H=group(x)
    # cube-orbit normalisation, of use also to radial Galerkin combinations
    n=np.array([(K==k).sum()/2 for k in sh])
    a,b=np.triu_indices(len(n))
    E=H[:,a]*H[:,b]
    E[:,a==b]-=1+2*H/np.sqrt(n)
    E[:,a==b]/=np.sqrt(2+2/n)
    V=np.column_stack([H,E,H**3])
    if d is None:return V
    X=r.form(x)
    return np.column_stack([V,X[:,d[0]]/d[1]])
def fit(f,B,Y):
    # Y shape n x targets; B x features
    W=B.T*weights
    M=W@B+np.eye(B.shape[1])*.002
    coef=np.linalg.solve(M,W@Y)
    return coef
def dataset(rng,fn,n,c):
    x=aux(rng,n)/np.sqrt(q)
    ux,_,_,G,_,F,_=fn(x,x)
    w=np.exp(.5*(q[61]-1)*norm(x)-ux)
    bx=r.form(x)
    const=np.stack(np.split(bx@r.S,2,1),1)
    ans=[]
    for _ in range(c):
        e=np.sqrt(v)*aux(rng,n)
        d=(r.residual(fn,x,a*x+e,bx)+r.residual(fn,x,a*x-e,bx))/2
        d[:,:2]+=const
        ans.append(d[:,:2].reshape(n,2,-1,3))
    sel=features(x,None)
    return w,sel,np.stack(ans,1)
def report(N=128,c=8):
    global weights
    r.tau=times;r.setup()
    tmp,fn=force.prepare()
    rng=np.random.default_rng(54370912)
    ans=[dataset(rng,fn,64,c) for _ in range(N)]
    w,X,raw=[np.concatenate(z) for z in zip(*ans)]
    print('static',len(w),'copies',c)
    V=raw[:,:,0].reshape(len(w),c,-1)*1e6
    Y=V.mean(1);X=np.column_stack([np.ones(len(X)),X])
    def both(W):
        return W/W.sum()
    from contextlib import nullcontext
    print('original')
    lev=[]
    for L in (1,1+len(sh),X.shape[1]-len(sh),X.shape[1]):
        G=X[:,:L]
        d=np.empty_like(Y)
        for i in (0,1):
            a=np.arange(len(w))%2==i
            weights=both(w[~a])
            d[a]=G[a]@fit(0,G[~a],Y[~a])
        noise=((V-Y[:,None])**2).mean(1)/(c-1)
        risk=(Y-d)**2-noise
        p=both(w)
        m=p@risk
        se=np.sqrt((p*p)@((risk-m)**2))
        print('basis',L,'mean abs ± sign sqrt and rms std')
        print((np.sign(m)*np.sqrt(abs(m))).reshape(-1,3).round(2))
        print(np.sqrt(se).reshape(-1,3).round(2))
    np.savez_compressed(Path(__file__).with_name('reg.npz'),w=w,radial=X[:,:1+len(sh)],target=Y,noise=noise)
if __name__=='__main__':report(*map(int,sys.argv[1:]))
