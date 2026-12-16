"""Independent nodes for fixed candidate, all 64 launch times. Diagnostic only."""
from full import *
from hashlib import sha256
import full
def run64(m=12,d=6,seed=1856250):
    trial=Full(.83,t=np.arange(64),quadratic=.9,control=True)
    tmp,fn=force.prepare()
    rng=np.random.default_rng(seed)
    # Verify numerical quadrature agreement on all sampled exponents.
    nodes,weights=np.polynomial.legendre.leggauss(24)
    err=[0.,0.,0.]
    def compare(S,A,r):
        a=.5*r*(1+nodes)
        v=.5*r*weights[:,None]*a[:,None]**np.arange(3)
        out=np.exp(S[:,None]*a-A[:,None]*a**2)@v
        test=integr(S,A,r)
        err[:]=max(err[0],abs(S).max()),max(err[1],abs(A).max()),max(err[2],abs(test-out).max())
        return out
    full.integr=compare
    data=[]
    start=time.time()
    for j in range(m):
        data.append(collect(trial,fn,rng,d,64))
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(fn.library._handle)
    tmp.cleanup()
    print('seed blocks copies runtime',seed,m,d,time.time()-start)
    print('max abs S, A, quadrature discrepancy',err)
    w,X,V=(np.concatenate(x) for x in zip(*data))
    print('shape',V.shape,'effective x',w.sum()**2/(w@w))
    w=w/w.sum()
    Q=(V.sum(-1)**2-(V**2).sum(-1))/(d*(d-1))
    pth=base/'validation.npz'
    np.savez_compressed(pth,w=w,q=Q,m=V.mean(-1),v=(V*V).mean(-1))
    print('compressed',sha256(pth.read_bytes()).hexdigest())
    summary()
def summary():
    with np.load(base/'validation.npz') as cache:
        w,Q,M=cache['w'],cache['q'],cache['m']
    def stat(Y):
        m=w@Y
        se=np.sqrt(w**2@((Y-m)**2))
        return m,se
    print('j oddRMS^2 oddSE evenRMS^2 evenSE (x1e8), odd mean, even mean (x1e4)')
    for j in range(64):
        a,b=stat(Q[:,j]*1e8)
        c=w@M[:,j]*1e4
        print('%2d'%j,*['%10.5f'%t for t in [a[0],b[0],a[1],b[1],*c]])
    for i in [0,8,16,48]:
        a,b=stat(Q[:,i:].mean(1)*1e8)
        print('time window',i,63,'estimate squared x1e8',a,'se',b,'rms x1e4',a**.5)
if __name__=='__main__':
    if '--cached' in sys.argv:summary()
    else:run64()
