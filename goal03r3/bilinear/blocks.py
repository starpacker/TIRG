"""Independent inner blocks for unbiased second moments of static defect pairs."""
from pilot import *
from itertools import combinations

def four(m=4096,seed=181242):
    rng=np.random.default_rng(seed)
    temp,op=force.prepare()
    raw=[]
    for j in range(m//64):
        x=aux(rng,64)/np.sqrt(q)
        def block():
            d=[]
            z=np.sqrt(2*h)*aux(rng,64)
            for t in [-1,1]:
                w,P,D=one(x,(1-h*q)*x+t*z,op)
                d.append(D)
            return w,P,sum(d)/2
        D=[]
        for _ in range(4):
            w,P,A=block()
            D.append(A)
        def pair(i,j):
            return (rows(P,D[i],D[j])+rows(P,D[j],D[i]))/2
        z=np.stack([pair(i,j) for i,j in combinations(range(4),2)],axis=1)
        raw.append(np.column_stack((w,z.reshape(64,-1))))
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(op.library._handle)
    temp.cleanup()
    return np.vstack(raw)
def stats(raw):
    w=raw[:,0]/sum(raw[:,0])
    z=raw[:,1:].reshape(-1,6,2,15)*1e9
    y=z.mean(1)
    means=w@y[:,0]
    def matrices(x):
        return np.einsum('ijk,ijl,i->kl',x,x[:,::-1],w,optimize=True)/6
    E=matrices(z[:,:,0]-means)
    O=matrices(z[:,:,1])
    return means,E,O
def best(stat):
    m,e,o=stat
    A=.163**2*e+.305**2*o
    x,C=np.linalg.eigh(A)
    print('min/max eigenvalues',x[[0,-1]])
    a=(C@((C.T@m)/np.maximum(x,x[-1]*1.e-8)))
    return a/np.linalg.norm(a)
def show(s,u):
    m,e,o=s
    p=np.array([m@u,u@e@u,u@o@u])
    if min(p[1:])<0:
        print('indefinite',p)
        return
    v=p[1:]**.5
    print('mean sdE sdO ratio',*('%.8g'%x for x in (m@u,*v,(m@u)/([.163,.305]@v))))
if __name__=='__main__':
    path=Path(__file__).with_name('pilot.npz')
    if not path.exists():
        np.savez(path,z=four())
    raw=np.load(path)['z']
    s=stats(raw)
    for c in list_filters()@coefficients().sum((1,2))[:,keep]:
        show(s,c*1.e-9)
    for x,y in [(raw[:2048],raw[2048:]),(raw[2048:],raw[:2048]),(raw,raw)]:
        v=best(stats(x))
        print(v.round(5))
        show(stats(x),v)
        show(stats(y),v)
