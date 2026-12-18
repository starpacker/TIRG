"""Compare static support candidates before fixing new integration data."""
from nodes import *
from scipy.special import logsumexp
import importlib.util
def dual(u,m,P):
    # Same scalar support as goal03r3/weakdual/conjugate/pilot.py
    lo=np.full_like(u,1/(2*P))
    hi=np.full_like(u,128.)
    def der(y):return np.log(y/u)+m-2*P*(y-u)
    for _ in range(25):
        y=(lo+hi)/2
        above=der(y)>0
        hi=np.where(above,hi,y)
        lo=np.where(above,y,lo)
    left=u-u*m-P*u**2
    z=lo-u
    right=lo*np.log(lo/u)-z+m*z-P*z*z+np.maximum(0,der(lo))*(hi-lo)
    return np.maximum(left,right)
def gram(D,N):
    C=np.einsum('ij,jkl->kil',H,D)
    m=np.concatenate([C,N.transpose(1,0,2)],axis=1)
    return m@m.transpose(0,2,1)
def cost(x,table,w,r,a=.0075,b=.002,P=2.3,C=10,cap=12.,eta=.03):
    alpha=1-(1-a)**16;beta=alpha*b/a
    lw,lr=table[:,:,0],table[:,:,1]
    W=np.exp(lw)
    u=np.clip(w[:,:,15],.25,12)
    t=np.clip(r,.25,8)
    lu=np.log(u)
    lq=np.clip(np.log(t)+lr-lw,-24,6)
    ell=lu-lq
    denom=logsumexp(lw+lu,axis=0)
    orbit=denom-logsumexp(lw+lq,axis=0)
    orient=np.maximum(-8.,np.log(4.)+lw+lu-denom)
    slope=((1-alpha)*orbit+alpha*ell+beta*orient)/(1+beta)
    bias=W*u*((1+beta)*slope-1)+np.exp(lr)*t
    supp=W*(1+beta)*dual(u,slope,P)
    D,N=directions(table)
    M=D+N
    amp=lambda x:np.sum(x*x,axis=-1)
    clip=lambda x:x/np.maximum(1.,np.sqrt(amp(x)/.00025)/cap)[:,:,None]
    Mc,Nc=clip(M),clip(N)
    # Q uses Nc as its drift. The aligned centering drift for J can
    # be any common vector. Use the average of the clipped true drifts.
    d=amp(M-Nc)
    mu=amp(M-Mc.mean(0))
    g=bound(gram(Mc-Nc,Nc),a/(1+eta),b/(1+eta))
    G=(1+eta)*np.minimum(g,4*.00025*cap**2)+(1+1/eta)*amp(M-Mc)
    # time column 15 refers to 48, column 0 refers to 63.
    s=(1-a)**np.arange(16)
    step=G[:,:,None]*s+d[:,:,None]*(1-s+a*s/2)+mu[:,:,None]*((1-s)*b/a+b*s/2)
    v=np.clip(w,0,9)
    charge=W*np.sum(v*step,2)
    cp=W*C*np.sum(step*step,2)
    return np.stack((bias,supp,charge,cp),2).mean(0)
def run(fn,n):
    rng=np.random.default_rng(91835037)
    vals=[]
    opts=[[.0075,.002,2.3,10.,12.,.03],[.0075,.002,2.2,25.,16.,.01],[.0075,.002,2.2,25.,30.,.001],[.0075,.002,2.1,25.,10.,.1]]
    tic=time.time()
    for _ in range(n//256):
        x=fourier(rng.standard_normal((256,123)))/np.sqrt(K+1.6)
        t=fn[1](x)
        v,r=trial(x)
        vals.append(np.stack([cost(x,t,v,r,*o) for o in opts],1))
    print('microseconds',(time.time()-tic)*1e6/n)
    a=np.concatenate(vals)/.627
    for o,y in zip(opts,a.transpose(1,0,2)):
        print(o,'means, total',y.mean(0),y.sum(1).mean(),'sd, max',y.sum(1).std(),y.sum(1).max(),flush=True)
if __name__=='__main__':
    fn=prepare()
    try:run(fn,8192)
    finally:fn[0]()
