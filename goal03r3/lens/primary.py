"""Single-field four-signed (three evaluated) camera test. Exploratory pricing only."""
from engine import *
import harmonic as gate
import odd
gate.harmonic()
cost=.9/64
u=gate.omega
q2=gate.k2
B=gate.b
def means(data,beta):
    X,H,Q,J=[data[:,i:i+len(q2)] for i in (15,25,35,45)]
    l=(X@q2)[:,None]
    term=gate.coef*np.exp(gate.slog+l*(1j*u))
    def price(g):
        m=H+g[:,None]*Q+g[:,None]**2*J
        return np.sum(term*np.exp(m@B),axis=1).real
    return np.stack([price(g) for g in (beta,-beta,0*beta)],1)
def primary(env,data,terms):
    # Exact 3 signs, with true derivative and rank-two weights.
    d=data[:,:,0].real
    f0,f1,df=d[:,2:5].T
    r,s,ell,L=d[:,5:9].T
    T=np.minimum(1,np.sqrt(cost/(.00025*f1)))
    V=np.stack((T,-T,np.zeros_like(T)),1)
    H=means(d,T)
    p=d[:,10,None]+V*(d[:,11,None]+V*d[:,12,None])
    J=(ell<0)[:,None]*(d[:,13,None]+V*d[:,14,None])
    C=(np.exp(1j*L[:,None]*u)@gate.coef).real
    al=np.exp(np.minimum(0,ell))
    c=1+16*.0005*f0;b=1+16*.0005*f1;e=16*.0005*df
    delta=c*b-e*e
    R=np.sqrt(delta)*np.exp(-8*(r*r*b-2*r*s*e+s*s*c)/delta)
    lin=r[:,None]+V*s[:,None]
    total=lin-.00025*(f0[:,None]+V*(2*df[:,None]+V*f1[:,None]))
    M=R[:,None]*np.exp(total)
    lo=p*(H+M*(al-C)[:,None])+M*(J*al[:,None])
    # S is the remainder coefficient of the higher-order response
    S=M*al[:,None]-lam*R[:,None]*(1+lin)
    def decomp(H):
        return np.stack(((H[:,0]+H[:,1])*.5,(H[:,0]-H[:,1])*.5,(H[:,0]+H[:,1])*.5-H[:,2]),1)
    U,Z,grad,active=[x[:,0].real for x in env.products(terms)]
    se,so,s0=decomp(S).transpose()
    z=decomp(lo)[:,:,None]*env.LO
    h0=U+lam*h*grad
    z[:,0]+=h0[:,0]+T[:,None]*lam*h*active[:,1]+se[:,None]*Z[:,0]+so[:,None]*Z[:,1]
    z[:,1]+=h0[:,1]+T[:,None]*lam*h*active[:,0]+se[:,None]*Z[:,1]+so[:,None]*Z[:,0]
    z[:,2]+=T[:,None]*lam*h*active[:,1]+s0[:,None]*Z[:,0]+so[:,None]*Z[:,1]
    return z
from functools import lru_cache
@lru_cache(None)
def original():
    # Candidate original u. Zero orders are computed explicitly.
    tm=63-np.arange(64)
    t=odd.a[odd.i]*odd.a[odd.j]*odd.a[odd.k]
    d=1-lam*(1-t)
    cc=odd.C[:,1,None]*(1-d[:,None]**tm)/(1-d[:,None])
    l=np.sum(.02*K/q)*(h*q[61]/(1-a[61]))*(1-(1-lam*(1-a[61]))**tm)
    dd=l-((odd.k==61)/q[odd.i])@cc
    zz=l**2/q[61]
    groups={}
    for p,w in zip(zip(odd.i,odd.j,122-odd.k),cc):
        key=tuple(sorted(p))
        groups[key]=groups.get(key,0)+w
    for (u,t,r),w in groups.items():
        zz+=(1+(u==t or t==r))*w**2/(q[u]*q[t]*q[r])
    return cc,dd,zz
def powers(env,x):
    cc,dd,zz=original()
    score=x[:,61,None].real*dd+((x[:,odd.i]*x[:,odd.j])*x[:,odd.k].conj()).real.copy()@cc
    return np.stack((.5*(score**2-zz),score),1)
def work(env,rng,n,c):
    x=sample(rng,n)
    avg=0;avg2=0
    for j in range(c):
        if j:x[:,123:]=sample(rng,n)[:,123:]
        data,terms=env.jet(x)
        z=primary(env,data,terms)*1.e6
        avg+=z
        avg2+=z*z
    G=powers(env,x)
    w=np.exp(.5*(q[61]-1)*data[:,1,0].real-data[:,0,0].real)
    signed=np.sum(avg[:,2]+np.sum(G*avg[:,:2],axis=1),axis=1)/c
    pair=(avg**2-avg2)/(c*(c-1))
    measure=lambda z:np.sum(env.w[None]*z[:,:2],axis=-1)
    return w,signed,measure(pair),measure(avg2/c),avg/c
def pilot(n=32,c=3):
    env=Engine()
    rng=np.random.default_rng(4861132646)
    t=time.perf_counter()
    rows=[work(env,rng,64,c) for _ in range(n)]
    W,f,p,s,avg=[np.concatenate(z) for z in zip(*rows)]
    print('rows',len(f),'cond',c,'sec',time.perf_counter()-t)
    print('mean and SE in micro')
    w=W/W.mean()
    for a in (f,p,s):
        X=w.reshape((len(w),)+(1,)*(a.ndim-1))*a
        print(X.mean(0),X.std(0)/np.sqrt(len(X)),np.min(X,axis=0),np.max(X,axis=0))
    print('single weighted RMS quantiles')
    print(np.quantile(np.sqrt(w[:,None]*s),[.1,.5,.9,.99,.999,1],axis=0))
    print('direct',np.mean(avg[:,2].sum(1)*w),'mean remainder',np.sum(np.mean(w[:,None]*avg[:,0],0)))
    np.savez_compressed(base/'primary.npz',w=W,f=f,p=p,s=s,mean=avg.mean(0))
if __name__=='__main__':pilot(*map(int,sys.argv[1:]))
