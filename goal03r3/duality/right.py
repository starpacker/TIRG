"""Diagnostics of a goal-oriented pair of trial solutions, single Gibbs time only."""
from poly import prepare
from odd import *
import odd
from pilot import tri
tau=np.array([0,1,4,8,12,15,16,20,24,32,40,48,55,59,62,63])
def setup():
    global poly,form,W,obs,power,op,S,AD,LO,RO,Odd,drift,lmom
    poly,form,power,idx,ms,fac,obs,W=prepare()
    Odd=np.array([len(p)%2 for p in idx])
    shape=1+0
    T=W[tau]
    # W[t+1] has already subtracted the first endpoint at t=15.
    target=W[tau+1].copy()
    target[tau==15]+=W[0]
    mask=1-2*Odd
    lin=(1+lam*(fac-1))[None,:,None]*T-target
    LO=T[:,obs].copy().transpose(1,0,2).reshape(3,-1)
    lin[:,obs]-=lam*(fac[obs]-1)[None,:,None]*T[:,obs]
    def split(z):
        y=z.transpose(1,0,2).reshape(len(idx),-1)
        return np.concatenate([(1-Odd[:,None])*y,Odd[:,None]*y],axis=1)
    T[:,obs]=0
    RO=split(T);S=split(lin)
    # exact OU first score at the complementary times
    tm=63-tau
    ar=a[odd.i]*a[odd.j]*a[odd.k]
    d=1-lam*(1-ar)
    d0=1-lam*(1-a[61])
    def table(base,delta):
        rows=[]
        for w,p in zip(base,delta):
            rows.append(w*(1-p**tm)/(1-p))
        return np.stack(rows)
    cc=table(odd.C[:,1],d)
    L=np.sum(.02*K/q)*(h*q[61]/(1-a[61]))*(1-d0**tm)
    dd=L-((odd.k==61)/q[odd.i])@cc
    zz=L**2/q[61]
    groups={}
    for p,w in zip(zip(odd.i,odd.j,122-odd.k),cc):
        key=tuple(sorted(p))
        groups[key]=groups.get(key,0)+w
    for (u,t,r),w in groups.items():
        assert not u==t==r
        zz+=(1+(u==t or t==r))*w**2/(q[u]*q[t]*q[r])
    lmom=(cc,dd,zz)
def low(x,y,ell,G,F,J):
    vis=force.vis
    B=-G[:,vis,None]+F[:,vis,None]*np.array([1.,-1.,0.])
    coef=x[:,vis,None]*2
    out=2.+((coef+h*B).conj()*B).real+(ell<0)[:,None,None]*((x[:,vis,None]+h*B+y[:,vis,None]).conj()*J[:,vis,None]).real
    return h*np.stack([out[:,K[vis]==i].mean(1) for i in tri],axis=1)
def residual(fn,x,y,bx):
    _,_,ell,G,Y,F,J=fn(x,y)
    C=gaussian(G,x,y)*np.exp(np.minimum(ell,0))
    E=scalar(y-x+h*G,F)/2
    p=np.exp(-h*norm(F)/4)
    o=C*p*np.sinh(E)
    e=C*p*np.cosh(E)
    D=form(y)-bx
    ve,vo=np.split(D@RO,2,1)
    lo=low(x,y,ell,G,F,J)
    mu=C*p*np.exp(E); nu=C*p*np.exp(-E)
    u=(mu[:,None]*lo[:,:,0]+nu[:,None]*lo[:,:,1])/2
    v=(mu[:,None]*lo[:,:,0]-nu[:,None]*lo[:,:,1])/2
    r=(e-lam)[:,None]*ve+o[:,None]*vo+u@LO
    t=(e-lam)[:,None]*vo+o[:,None]*ve+v@LO
    center=(e-C)[:,None]*ve+o[:,None]*vo+(u-C[:,None]*lo[:,:,2])@LO
    return np.stack((r,t,center),1)
def one(fn,rng,m,copies):
    x=aux(rng,m)/np.sqrt(q)
    ux,_,_,G,_,F,_=fn(x,x)
    w=np.exp(.5*(q[61]-1)*norm(x)-ux)
    cc,dd,zz=lmom
    pred=x[:,61,None].real*dd+((x[:,odd.i]*x[:,odd.j])*x[:,odd.k].conj()).real@cc
    bx=form(x)
    const=np.stack(np.split(bx@S,2,1),1)
    A=B=0
    for k in range(copies):
        e=np.sqrt(v)*aux(rng,m)
        d=(residual(fn,x,a*x+e,bx)+residual(fn,x,a*x-e,bx))/2
        d[:,:2]+=const
        A+=d
        B+=d*d
    avg=A.reshape(m,3,-1,3)/copies
    f=avg[:,2]+pred[:,:,None]*avg[:,1]+.5*(pred**2-zz)[:,:,None]*avg[:,0]
    return w,avg,((A*A-B)/(copies*(copies-1))).reshape(m,3,-1,3),f
def run(n,c,seed=7895230,file='right.npz'):
    setup()
    tmp,fn=force.prepare()
    rng=np.random.default_rng(seed)
    w,avg,var,f=[np.concatenate(z) for z in zip(*(one(fn,rng,64,c) for _ in range(n)))]
    w/=w.sum()
    def mean(x):return np.einsum('n,n...->...',w,x)
    def sd(x):return np.sqrt(np.einsum('n,n...->...',w**2,(x-mean(x))**2))
    t=63-tau
    weights=np.gradient(tau.astype(float))
    weights[5]=2;weights[6]=2.5
    weights[0]=weights[-1]=1.
    assert weights.sum()==64
    b=var[:,:2]-mean(avg[:,:2])**2
    b[:,1]=var[:,1]
    for j in range(3):
        print('sample, copies, shell',len(w),c,tri[j])
        u=f[:,:,j]@weights
        v=avg[:,2,:,j]@weights
        print('mean and se of total direct and bilinear in micro-units',*[a*1e6 for a in (mean(v),sd(v),mean(u),sd(u))])
        for r in range(2):
            m2,s2=mean(b[:,r,:,j]),sd(b[:,r,:,j])
            val=np.sqrt(np.maximum(0,m2))
            rough=np.sqrt(np.maximum(0,m2)+s2)
            print(['even','odd'][r],'pointwise residual *1e6',np.round(1e6*val,3))
            print('cost per radius ramp 0..1 in micro-units',1e6*((t/64)*weights@val),1.e6*((t/64)*weights@rough))
    np.savez_compressed(Path(__file__).with_name(file),t=t,w=weights,r2=mean(b),se2=sd(b),signal=mean(f),error=sd(f))
if __name__=='__main__':run(*map(int,sys.argv[1:]))
