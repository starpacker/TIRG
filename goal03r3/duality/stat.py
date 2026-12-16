"""All 64 residuals and compressed bilinear price. Pilot only."""
import calibrate as cal
from odd import *
import odd
r=cal.r
import time
def setup():
    def ref():
        pack=cal.refine(cal.poly.prepare())
        tmp,basis,power,idx,ms,fac,obs,W=pack
        W=W[:,:,:1]
        print('backward proxy',np.sqrt((W**2*ms[None,:,None]).sum(1))[[0,1,15,16,22,43,61]].ravel())
        return tmp,basis,power,idx,ms,fac,obs,W
    r.tau=np.arange(64)
    r.prepare=ref
    r.setup()
def data(fn,rng,n,c):
    x=aux(rng,n)/np.sqrt(q)
    ux,_,_,G,_,F,_=fn(x,x)
    w=np.exp(.5*(q[61]-1)*norm(x)-ux)
    cc,dd,zz=r.lmom
    pred=x[:,61,None].real*dd+((x[:,odd.i]*x[:,odd.j])*x[:,odd.k].conj()).real@cc
    bx=r.form(x)
    const=np.stack(np.split(bx@r.S,2,1),1)
    Z=[]
    for j in range(c):
        d=np.sqrt(v)*aux(rng,n)
        a1=r.residual(fn,x,x*a+d,bx)
        a2=r.residual(fn,x,x*a-d,bx)
        out=(a1+a2)*.5
        out[:,:2]+=const
        Z.append(out)
    Y=np.stack(Z,1)
    c0=np.sum((Y.mean(1)[:,:]*np.stack((.5*(pred**2-zz),pred,np.ones_like(pred)),1)),axis=(1,2))
    return w,Y[:,:,:2],c0,Y[:,:,2].sum(-1)
def pilot(m,c,file='trial.npz'):
    setup()
    tmp,fn=force.prepare()
    rng=np.random.default_rng(713672)
    tt=time.time()
    w,Y,f,g=[np.concatenate(v) for v in zip(*(data(fn,rng,64,c) for _ in range(m)))]
    n=len(w)
    print(n,c,'sec',time.time()-tt)
    print('w range',w.min(),w.max(),w.mean(),w.std())
    w=w/w.mean()
    D=w*f*1e6
    print('signed mean',D.mean(), D.std(),D.std()/np.sqrt(n))
    print('direct',np.mean(w*g.mean(1))*1e6)
    idx=[0,5,15,16,30,48,63]
    adj=Y*1e6
    w=w[:,None,None]
    c1=np.mean(w*adj.mean(1),0)
    print('mean',c1[:,idx])
    # center the even residuals, include mass price separately
    adj[:,:,0]-=c1[0]
    raw=w[:,None]*adj**2
    pair=w*((adj.sum(1))**2-(adj**2).sum(1))/(c*(c-1))
    rms=np.sqrt(np.maximum(0,pair.mean(0)))
    se=pair.std(0)/np.sqrt(n)
    print('rms',rms[:,idx])
    print('m2 se',se[:,idx])
    print('one',np.sqrt(raw.mean((0,1)))[:,idx])
    print('weighted root-moment ratio',((raw**2).mean((0,1))**.25/raw.mean((0,1))**.5)[:,idx])
    print('largest',np.sqrt(raw.max((0,1)))[:,idx])
    print('maximum pair',pair.max(0)[:,idx])
    print('mean mass',c1[0].sum())
    print('endpoint rms',D.std(),(w[:,0,0]*g.mean(1)*1e6).std())
    np.savez_compressed(Path(__file__).with_name(file),signal=D,main=g.mean(1),ms=pair.mean(0),se=se,bias=c1,one=raw.mean((0,1)))
if __name__=='__main__':pilot(*map(int,sys.argv[1:]))
