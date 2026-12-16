"""Static bridge for hidden trilinear entrance responses."""
from commute import triangles,tri,covectors
from pilot import *
def trirow(x,y,op):
    ux,uy,ell,gx,gy,fx,J=op(x,y)
    wt=np.exp(.835*inner(x,x)-ux)
    acc=np.exp(np.minimum(0,ell))
    z=y-(1-h*q)*x
    def stat(sig):
        d=-gx+sig*fx
        u=d+q*x
        ratio=np.exp((inner(z,u)*.5-h*inner(u,u)/4))
        m=x+h*d
        Y=tri(m)
        corr=np.column_stack([(covectors(m,y,j)*J).sum(1).real for j in range(2)])
        return Y+ratio[:,None]*((acc-1)[:,None]*(Y-tri(x))+h*(ell<0)[:,None]*acc[:,None]*corr)
    A=stat(1)
    B=stat(-1)
    return wt,tri(x),(A+B)/2,(A-B)/2
def runtri(m=4096,n=4,seed=181245):
    rng=np.random.default_rng(seed)
    temp,op=force.prepare()
    raw=[]
    for j in range(m//64):
        x=aux(rng,64)/np.sqrt(q)
        D=[]
        for _ in range(n):
            z=np.sqrt(2*h)*aux(rng,64)
            w,T,U,V=trirow(x,(1-h*q)*x+z,op)
            _,_,A,B=trirow(x,(1-h*q)*x-z,op)
            D.append(np.stack([(U+A)/2,(V+B)/2],axis=1))
        raw.append(np.column_stack((w,T,np.stack(D,axis=1).reshape(64,-1))))
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(op.library._handle)
    temp.cleanup()
    return np.vstack(raw)
def report(raw):
    w=raw[:,0]/sum(raw[:,0])
    T=raw[:,1:3]
    K=raw[:,3:].reshape(len(raw),-1,2,2)
    lam=(w[:,None]*T*K[:,:,0].mean(1)).sum(0)/(w@(T*T))
    print('lambda, base RMS',lam,np.sqrt(w@(T*T)))
    A=K[:,:,0]-T[:,None,:]*lam
    B=K[:,:,1]
    m=w@B.mean(1)
    sd=lambda V:np.sqrt(w@(V.mean(1)**2))
    def disjoint(V):
        n=V.shape[1]
        return np.sqrt(w@((V.sum(1)**2-(V**2).sum(1))/(n*(n-1))))
    print('mean source, se',m,np.sqrt((w**2)@((B.mean(1)-m)**2)))
    print('price even density sd (Jensen, replica)',sd(B-m),disjoint(B-m))
    print('price odd density rms (Jensen, replica)',sd(A),disjoint(A))
    sys.path.insert(0,str(root/'zero'))
    from project import sharp
    radius=np.array([float(x.b) for x in sharp(False)[1]])
    import csv
    with (root/'clock/prefix.csv').open() as f:
        U=np.array([0]+[float(s[1])/1.e8 for s in list(csv.reader(f))[1:]])
    l=u=np.zeros(2)
    for j in range(64):
        mismatch=U[j]*sd(B-m)+radius[j]*sd(A)
        l=lam*l+m-mismatch
        u=lam*u+m+mismatch
        if j+1 in [16,32,48,56,64]:
            print(j+1,l,u,'RMS ratio',u/np.sqrt(w@(T*T)))
if __name__=='__main__':
    p=Path(__file__).with_name('tri.npz')
    if not p.exists():np.savez(p,z=runtri())
    report(np.load(p)['z'])
