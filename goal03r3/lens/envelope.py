"""Pilot single-row polynomial dilation envelope, using the joint complex direction."""
from primary import *
from scipy.special import ndtr,ndtri,betaincinv
# Fixed normalizer multiplier, checked independently against exact q if used.
Z=1.273945*np.exp(.5*np.log(q/(K+2)).sum())
k0=np.abs(gate.coef)*np.exp(gate.slog.real)
lin1=k0@u
lin2=k0@(u*u)
lin3=k0@(u**3)
lin4=k0@(u**4)
def field(env,x,g):
    data,terms=env.jet(x,g)
    lin,Zs,grad,active=env.products(terms)
    # squares of time weight factors
    lo=env.LO
    w=env.w
    def nm(pol):
        return np.sqrt(np.sum(abs(pol)**2*w[None,None],axis=-1))
    m=len(x)
    sh=len(q2)
    def take(a):return np.ascontiguousarray(data[:,a:a+sh,:7].transpose(0,2,1))
    X,H,Q,J=[take(k) for k in (15,25,35,45)]
    head=gate.coef*np.exp(gate.slog+X[:,0].real@q2[:,None]*(1j*u)+H[:,0].real@B)
    # degree 0..6 Taylor jet of the affine characteristic approximation
    g0=np.column_stack([(head@(1j*u)).real[:,None]*q2,(head@B.T).real])
    gc=np.einsum('bk,btk->bt',g0,np.concatenate([X,H],axis=2))
    gc[:,0]=head.sum(1).real
    def prod(a,b,n=13):
        out=np.zeros((len(a),n),complex)
        for i in range(a.shape[1]):out[:,i:i+b.shape[1]]+=a[:,i,None]*b
        return out
    m0=np.zeros((m,13,2,64),complex)
    m0[:,:5]=lin
    m0[:,:7]+=lam*h*grad
    m0[:,:6,1]+=lam*h*active[:,:,0]
    for i in range(2):
        m0[:,:,i]+=prod(data[:,10+i,:7],gc)[:,:,None]*lo
    # fixed constants controlling w(g+r) by concavity of the quartic exponent
    d=data[:,:,0].real
    _,_,_,G,_,_,_=env.base(x[:,:123],x[:,:123])
    slope=np.sqrt(norm((q*x[:,:123]-G)/np.sqrt(q)))
    wt=(q[61]-1)/2*d[:,1]-d[:,0]
    T,H2=abs((X-H)@q2),abs(H)@(q2*q2*4*h)
    T[:,0]=H2[:,0]=0
    def pair(y):
        return abs(y@q2),abs(y)@(q2*q2*4*h)
    # theta=0 correction amplitudes and potential
    cf=pair(Q)
    Y=abs(data)
    dlog=np.zeros_like(Y[:,7]);dlog[:,1:]=Y[:,7,1:]
    def fix(y,n=25):
        return np.pad(y,((0,0),(0,n-y.shape[1])))
    def arrange(x):
        return [x[:,i] for i in range(x.shape[1])]
    def two(x):return [x[:,:,j] for j in range(2)]
    coeff=arrange(Y[:,:15])+[dlog,T,H2,*cf,abs(J)@q2,abs(gc)]+two(nm(m0))
    # Both time profiles are needed for each parity contribution to Z and grad.
    for j in range(2):
        def norms(u):
            return np.sqrt((abs(u[:,:,j])**2)@w.T)
        coeff+=two(norms(Zs))+two(norms(lam*h*active))
    # age scalar envelope for the first-order weak trial, max over driving times
    A=original()
    p=x[:,:123]
    v=g[:,:123]
    def active_u(p,v):
        i,j,k=odd.i,odd.j,122-odd.k
        M=np.stack((p[:,i]*p[:,j]*p[:,k],p[:,i]*p[:,j]*v[:,k]+p[:,i]*p[:,k]*v[:,j]+p[:,j]*p[:,k]*v[:,i],
            v[:,i]*v[:,j]*p[:,k]+v[:,i]*v[:,k]*p[:,j]+v[:,j]*v[:,k]*p[:,i],v[:,i]*v[:,j]*v[:,k]),1)
        Z=M@A[0]
        Z[:,0]+=p[:,61,None]*A[1]
        Z[:,1]+=v[:,61,None]*A[1]
        return np.max(abs(Z),axis=-1)
    coeff.append(active_u(p,v))
    return np.ascontiguousarray(np.stack([fix(xx) for xx in coeff],1)),wt,slope,d[:,7]
def upper(env,raw,scale,rad,coarse=False,verbose=False):
    coeff,wt,slope,ell=raw
    power=(scale[:,None]**np.arange(25)).T
    values=(coeff.reshape(-1,25)@power).reshape(len(wt),-1,len(scale))
    (_,_,d2,f2,df,r,s,_,L,dL,p0,p1,p2,j0,j1,de,T,G,W1,W2,U2,C,me,mo,
     ze,zeo,ge,geo,zoe,zo,goe,go,sc)=values.transpose(1,0,2)
    def sq(x,y):return lin2*x*x+2*lin3*x*y+lin4*y*y
    d0=.5*sq(T,G)
    h1=lin1*W1+lin2*W2
    h2=lin1*U2+.5*sq(W1,W2)
    le,lo=np.sqrt(env.w@env.LO**2)
    # Deterministic part. For theta in [0,1], 1-theta <= .082 (A/b)^2.
    ap=.00025*f2
    bp=.00025*d2
    aa=.0005*df
    loss=.082*(ap/cost)**2
    med=goe+le*(p0*h2+p1*h1+p2*1.005)
    mod=geo+lo*p1*C
    me=me+le*p0*d0+med
    mo=mo+lo*(p1*(d0+h2)+(p0+p2)*h1)+loss*mod
    B1=np.exp(1/16)*(1+16*(ap+bp))
    t=r+ap+bp
    z=s+aa
    if coarse:
        cut=.94
        eps=1.005
        ce=1.+lam*(1+r)
        co=1.+lam*s
    else:
        eps=.00457+dL+.074*(L/1.5)**8
        cut=np.maximum(.06,lam-np.exp(np.minimum(0,ell[:,None]))+de)
        ce=cut+lam*(ap+bp+.5*(t*t+z*z))
        co=cut*z+lam*(aa+z*(t+.5*z))
    pe=eps*(p0+p2)+j0
    po=eps*p1+j1
    re=me+B1*(le*(pe+z*po)+ce*ze+co*zoe)
    ro=mo+B1*(lo*(po+z*pe)+ce*zo+co*zeo)
    if verbose:
        print('aa/term',lin1,lin2,lin3,lin4)
        for x in ('B1','ce','co','eps','dL','L','cut','d0','h1','h2','z','loss','pe','po','med','mod','me','mo','ze','zo','re','ro'):
            print(x,np.quantile(locals()[x][:,-1],[.5,.99,1]))
    total=np.stack((re,ro),1)
    ew=np.exp(np.minimum(1.5*(q[61]-1)**2,wt[:,None]+slope[:,None]*rad+(q[61]-1)/(2*q[61])*rad**2))/Z
    return total*np.sqrt(ew)[:,None]*1e6
def stage(n):
    env=Engine()
    env.meta,env.base=force.prepare()
    rng=np.random.default_rng(191762516)
    start=time.perf_counter()
    out=[field(env,*sample(rng,32,True)) for _ in range(n)]
    raw=[np.concatenate(z) for z in zip(*out)]
    print('n,sec',len(raw[0]),time.perf_counter()-start)
    np.savez_compressed(base/'envelope.npz',**dict(zip(('coeff','wt','slope','ell'),raw)))
    return env,raw
def brief(env,raw):
    t=np.array([0,.125,.25,.5,.75,1,1.5,2.])
    values=upper(env,raw,t/1.8,t,verbose=True)
    print('amplitude sqrt(w/Z)*1e6')
    for j in range(2):
        print(np.quantile(values[:,j],[.50,.90,.99,.999,1.],axis=0).round(2))
if __name__=='__main__':brief(*stage(int(sys.argv[1])))
