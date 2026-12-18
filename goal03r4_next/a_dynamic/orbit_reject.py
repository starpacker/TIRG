"""Static angular and first-rejection pilot. Never generates dynamics."""
from counts import here,verified,scan,project,hide,wave,np,iv,R,fftn,ifftn,csv,hashlib
def one(j,total,source,token):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([scan.ctx['seed'],j])))
    fields=[];xs=[];n=0;sha=hashlib.sha256()
    for i in range(0,total,1024):
        z=rng.standard_normal((1024,123))
        w=z[:,:61]+1j*z[:,62:]
        x=np.column_stack([w,z[:,61]*np.sqrt(2.),w[:,::-1].conj()])/np.sqrt(2*(scan.force.K+1.6))
        f=scan.moment(x)
        p=np.exp(-f[2]/24+.3*f[0]-.54)-rng.random(len(x))
        assert abs(p).min()>1e-12
        ix=np.flatnonzero(p>0)[:scan.n-n]
        sha.update(np.asarray(i+ix,dtype='<i8').tobytes())
        n+=len(ix);xs.append(x[ix]);fields.append(f[:,ix])
    assert n==scan.n
    f=np.column_stack(fields)
    x=np.vstack(xs)
    B,R0,V,W,D=f[:5]
    sha.update(np.array([np.ceil(1e10*y+100) for y in (np.sqrt(D)/R0,.0000064*D,.0000064*W)],dtype='<i8').tobytes())
    assert sha.hexdigest()==source
    assert hashlib.sha256(scan.prices(f).astype('<i8').tobytes()).hexdigest()==token
    trial=scan.prices(f)/1e13
    return x,trial
def calc(x):
    a=np.zeros((len(x),13,13,13),complex)
    k=(slice(None),*wave.T)
    def ifft(y):
        a[k]=y
        return ifftn(a,axes=(1,2,3),norm='forward',workers=1).real
    def fft(y):return fftn(y,axes=(1,2,3),norm='forward',workers=1)[k]
    def inn(a,b):return (a.conj()*b).sum(1).real
    def norm(x):return np.sqrt(inn(x,x))
    def n4(y):return (y**4).mean((1,2,3))**.25
    field=ifft(x)
    f1=fft(sum(ifft(3j*a*x)**2 for a in wave.T))
    f2=fft(field**2)
    Q=scan.force.K+1
    g=Q*x+fft(field**3)/6
    m=x-.001*g
    e0=np.zeros_like(x);e0[:,61]=1.
    basis=[]
    def proj(v):
        for q in basis:v=v-inn(q,v)[:,None]*q
        return v
    def add(v):
        p=proj(v);assert norm(p).min()>1e-6
        basis.append(p/norm(p)[:,None])
    for q in (e0,f1,f2):add(q)
    angle=norm(proj(x))
    add(x)
    v=proj(Q**2*m)
    b=norm(v)
    unit=v/b[:,None]
    cost=inn(g,g)-inn(Q*m,Q*m)
    return np.column_stack([inn(x,x),n4(field),norm(g),n4(ifft(g)),angle,b,n4(ifft(unit)),cost])
def process(j):
    with np.load(scan.here.parent/'gibbs_fix/fields_512.npz') as a:
        with (scan.here/'prices.csv').open() as f: rows=list(csv.reader(f))
        x,t=one(j,int(a['total'][j]),a['sha'][j],rows[j][1])
    p=np.vstack([calc(x[i:i+128]) for i in range(0,len(x),128)])
    return np.column_stack([t,p])
if __name__=='__main__':
    verified.verify()
    scan.ctx['prepare']()
    j=32
    r=process(j)
    print('pilot',j)
    print(np.quantile(r,[.10,.25,.50,.75,.90,.95,.99],axis=0))
    for z in (2500,3000,3500):
        for f in (900,1100,1300):
            p=(r[:,0]<.000499)&(r[:,1]<4.45)&(r[:,2]<3)&(r[:,3]<100)&(r[:,4]<155)&(r[:,5]>.95)&(r[:,6]>z)&(r[:,7]<1.6)&(r[:,8]<f)
            print(z,f,int(p.sum()),p.mean())
    print('sum Q2',sum((scan.force.K+1)**2))
