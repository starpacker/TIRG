"""U statistic on disjoint conditional replicas."""
from mobius import *
from math import comb
def many(m=1024,n=16,seed=181243):
    rng=np.random.default_rng(seed)
    temp,op=force.prepare()
    raw=[]
    for j in range(m//64):
        x=aux(rng,64)/np.sqrt(q)
        D=[]
        for _ in range(n):
            z=np.sqrt(2*h)*aux(rng,64)
            w,P,Y=one(x,(1-h*q)*x+z,op)
            _,_,Z=one(x,(1-h*q)*x-z,op)
            D.append((Y+Z)/2)
        sums=np.zeros((64,2,15))
        marg=np.zeros((n,64,2,15))
        sq=np.zeros((64,2,15,15))
        for i,l in combinations(range(n),2):
            a=(rows(P,D[i],D[l])+rows(P,D[l],D[i]))*.5e9
            marg[i]+=a
            marg[l]+=a
            sums+=a
            sq+=a[:,:,:,None]*a[:,:,None,:]
        cross=sums[:,:,:,None]*sums[:,:,None,:]+sq-np.einsum('nbki,nbkj->bkij',marg,marg)
        cross/=comb(n,2)*comb(n-2,2)
        raw.append(np.column_stack((w,sums.reshape(64,-1)/comb(n,2),cross.reshape(64,-1))))
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(op.library._handle)
    temp.cleanup()
    return np.vstack(raw)
def sums(raw):
    w=raw[:,0]/raw[:,0].sum()
    m=w@raw[:,1:16]
    e,o=(w@raw[:,31:]).reshape(2,15,15)
    return m,e-np.outer(m,m),o
def test(s,t,n):
    m,e,o=s
    W=np.array([x for i,x in enumerate(Bi) if kinds[T[keep][i]].sum()+kinds[S[keep][i]].sum()>=n])
    A=.163**2*e+.305**2*o
    p=W@A@W.T
    eig=np.linalg.eigvalsh(p)
    print('eigen range',eig[[0,-1]])
    for penalty in (1.e-5,1.e-6):
        u=W.T@np.linalg.solve(p+np.eye(len(p))*max(penalty,penalty-eig[0]),W@m)
        u/=np.linalg.norm(u)
        print('train',end=' ')
        show(s,u)
        print('test',end=' ')
        show(t,u)
        if n==3 and penalty==1e-5:print('direction',u.round(5))
if __name__=='__main__':
    path=Path(__file__).with_name('many.npz')
    if not path.exists():
        np.savez(path,z=many())
    raw=np.load(path)['z']
    old=np.load(Path(__file__).with_name('pilot.npz'))['z']
    s,t=sums(raw),stats(old)
    for c in list_filters()@coefficients().sum((1,2))[:,keep]:
        show(s,c*1.e-9)
    for n in [1,3,4]:
        print('degree at least',n)
        test(s,t,n)
        test(t,s,n)
