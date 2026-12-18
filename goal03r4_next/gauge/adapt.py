"""Initial selective submeasure and a conditional contraction for all posteriors.
No unknown density appears in the integrand.
"""
from assemble import *
# Refined support for all group representatives without a hard switch on M.
def local(x,table,w,r,a=.0075,b=.00165,P=2.15,C=12,cap=11.,c=.4119):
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
    L=(1-alpha)*orbit+alpha*ell+beta*orient
    # J uses nonnegative unnormalized KL on the orbit, including its mass correction.
    bias=u*(L-1)
    supp=(1+beta)*dual(u,L/(1+beta),P)
    erase=(8.32+beta)*u+8.32**2/(4*P*(1+beta))
    init=W*np.minimum(bias+supp,erase)+np.exp(lr)*t
    D,N=directions(table)
    M=D+N
    amp=lambda x:np.sum(x*x,axis=-1)
    mx=amp(M)
    # The G-compatible comparator uses clipped N, the true M is unchanged.
    Nc=N/np.maximum(1.,np.sqrt(amp(N)/.00025)/cap)[:,:,None]
    d=amp(M-Nc)
    center=M.mean(0)
    center/=np.maximum(1.,np.sqrt(amp(center)/.00025)/7.5)[:,None]
    mu=amp(M-center)
    g=bound(gram(M-Nc,Nc),a,3*c*b)
    good=g<=.035
    G=np.where(good,g,(np.sqrt(mx)+np.sqrt(.00025)*cap)**2)
    s=(1-a)**np.arange(16)
    step=G[:,:,None]*s+d[:,:,None]*(1-s+a*s/2)+mu[:,:,None]*((1-s)*b/a+b*s/2)
    v=np.clip(w,0,9)
    charge=W*np.sum(v*step,2)
    cp=W*C*np.sum(step*step,2)
    # Return one orbit-averaged row. The cap/switch is orbit invariant.
    return np.stack((init,charge,cp,W*supp,W*(~good)),2).mean(0)
def test(fn,n):
    rng=np.random.default_rng(8224531818)
    vals=[]
    opts=[[.0075,.00165,2.15,12.,8.],[.0075,.0015,2.15,12.,10.],
          [.007,.0017,2.2,12.,12.],[.0075,.00165,2.15,12.,15.],
          [.008,.00175,2.2,16.,10.],[.006,.0015,2.1,16.,12.]]
    tic=time.time()
    for _ in range(n//256):
        x=fourier(rng.standard_normal((256,123)))/np.sqrt(K+1.6)
        t=fn[1](x)
        v,r=trial(x)
        vals.append(np.stack([local(x,t,v,r,*o) for o in opts],1))
    print('microseconds',(time.time()-tic)*1e6/n)
    a=np.concatenate(vals)/.627
    for o,y in zip(opts,a.transpose(1,0,2)):
        print(o,'means, total',y.mean(0),y[:,:3].sum(1).mean(),'sd, max',y[:,:3].sum(1).std(),y[:,:3].sum(1).max(),flush=True)
if __name__=='__main__':
    fn=prepare()
    try:test(fn,12288)
    finally:fn[0]()
