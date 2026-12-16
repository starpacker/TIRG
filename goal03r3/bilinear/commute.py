"""Exact paired single-site bridge projection onto cubic tests."""
from many import *
triangles=[]
for leg in ([[1,0,0],[1,1,0],[-2,-1,0]],[[1,0,0],[0,1,0],[-1,-1,0]]):
    shape=np.unique(np.array(leg)@R,axis=0)
    triangles.append(np.searchsorted(force.code(WAVE),force.code(shape)))
def tri(x):
    return np.stack([x[:,a].prod(2).real.mean(1) for a in triangles],axis=1)
def covectors(m,y,j):
    r=triangles[j]
    a,b=m[:,r],y[:,r]
    def grads(A):
        return np.roll(A,1,axis=2)*np.roll(A,2,axis=2)
    u=(grads(a)+grads(a+b)+grads(b))/6
    f=np.zeros_like(y)
    for i in range(r.shape[0]):
        f[:,r[i]]+=u[:,i]/len(r)
    return f
def correction(x,y,m,P,Y,g0,J,g,r,wt,re,ro,ratio,*_):
    out=[]
    b=tri(m)-tri(x)
    delta=poly(Y)-lam[:11]*P
    for j in range(len(triangles)):
        M=covectors(m,y,j)
        d=diff(Y,Y,M[:,122-ix])
        for base,aux in ((re,ro),(ro,re)):
            slope=base[:,None]*(J+r)+aux[:,None]*g
            B=base*b[:,j]+h*(M*slope).sum(1).real
            out.append((wt*B)[:,None,None]*delta-(2*h*wt*base)[:,None,None]*lam[:11]*d)
    return out
def estimator(P,Y,Z):
    ev,od=np.moveaxis(rows(P,Y[:,:5],Z[:,:5]),1,0)
    ans=[ev,od]
    for j in range(2):
        R=Y[:,5+2*j]
        H=Y[:,6+2*j]
        W=(R[:,:,T]*Z[:,2,:,S].transpose(1,2,0)+H[:,:,T]*Z[:,1,:,S].transpose(1,2,0))*P[:,:,M]
        Q=W.real.mean(1)
        ans.append((Q-Q[:,ends])[:,keep])
    return np.stack(ans,1)
def calc(seed=181244,m=4096,extra=correction):
    rng=np.random.default_rng(seed)
    tmp,op=force.prepare()
    out=[]
    for _ in range(m//64):
        x=aux(rng,64)/np.sqrt(q)
        def block():
            z=np.sqrt(2*h)*aux(rng,64)
            w,P,u=one(x,(1-h*q)*x+z,op,extra)
            _,_,v=one(x,(1-h*q)*x-z,op,extra)
            return w,P,(u+v)/2
        w,P,Y=block()
        _,_,Z=block()
        A=.5*(estimator(P,Y,Z)+estimator(P,Z,Y))
        out.append(np.column_stack([w,tri(x),A.reshape(len(x),-1)]))
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(op.library._handle)
    tmp.cleanup()
    return np.vstack(out)
def opt():
    s=sums(np.load(Path(__file__).with_name('many.npz'))['z'])
    m,e,o=s
    A=.163**2*e+.305**2*o
    for n in [1,3]:
        W=np.array([x for i,x in enumerate(Bi) if kinds[T[keep][i]].sum()+kinds[S[keep][i]].sum()>=n])
        u=W.T@np.linalg.solve(W@A@W.T+np.eye(len(W))*1e-5,W@m)
        yield u/np.linalg.norm(u)
def check(raw):
    b=raw[:,1:3]
    w=raw[:,0]/raw[:,0].sum()
    A=raw[:,3:].reshape(-1,4,15)
    L=np.linalg.cholesky((w[:,None]*b).T@b)
    print('triangle RMS',L)
    for u in opt():
        proj=A@u
        m=w@proj[:,0]
        pre=proj[:,1,None]*b
        tot=pre+proj[:,2:]
        print('signal, raw, commutator, total projection, se')
        print(m,w@pre,w@proj[:,2:],w@tot,np.sqrt((w**2)@((tot-w@tot)**2)))
        for y in [pre,tot]:
            print('projected odd price / signal',.305*np.linalg.norm(np.linalg.solve(L,w@y))/abs(m))
if __name__=='__main__':
    pth=Path(__file__).with_name('commute.npz')
    if not pth.exists():np.savez(pth,z=calc())
    check(np.load(pth)['z'])
