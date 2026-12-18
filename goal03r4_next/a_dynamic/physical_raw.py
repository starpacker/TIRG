"""Four-proposal information-loss diagnostic, archived single-field source only."""
import hashlib,csv
from counts import here,verified,scan,hide,wave,np,iv,R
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

    hidden=D.copy()
    for out in ((1,0,0),(1,1,0),(1,2,0),(2,1,0)):
        i,k=np.where((wave[:,None,:]+wave[None,:,:]==out).all(axis=2))
        a=(x[:,i]*x[:,k])@(-9*(wave[i]*wave[k]).sum(axis=1))
        hidden-=2*abs(a)**2
    low=1e-7*hidden
    assert np.isfinite(low).all() and low.min()>0
    A=np.zeros((2,13,13,13),complex)
    ix=(slice(None),*wave.T)
    def derivative(d):
        A[ix]=3j*x[:2]*d
        return np.fft.ifftn(A,axes=(1,2,3),norm="forward").real
    G=sum(derivative(d)**2 for d in wave.T)
    f=np.fft.fftn(G,axes=(1,2,3),norm="forward")[ix][:,hide]
    err=abs(low[:2]-1e-7*(abs(f)**2).sum(1)).max()
    assert err<1e-10
    c=2*(low-1e-9)/5e-4
    v=np.clip(c,1,64)
    prices=np.floor(np.maximum(0,np.log(v)-1e-9)*1e10).astype('<i8')
    hits=(c<=1).astype('<i8')
    sha=hashlib.sha256(np.column_stack([prices,hits]).astype('<i8').tobytes()).hexdigest()
    print(j,sha,prices.sum(),hits.sum(),np.min(c),err,flush=True)
    return int(prices.sum()),int(hits.sum())
def main():
    assert __debug__ and hashlib.sha256((here/'physical_scope.md').read_bytes().replace(b'\r\n',b'\n')).hexdigest()==SCOPE
    verified.verify()
    scan.ctx['prepare']()
    with np.load(scan.here.parent/'gibbs_fix/fields_512.npz') as a:
        with (scan.here/'prices.csv').open() as f: rows=list(csv.reader(f))
        counts=[one(j,int(a['total'][j]),a['sha'][j],rows[j][1]) for j in range(24,32)]
    print('total',8*scan.n,sum(x for x,y in counts),sum(y for x,y in counts))
if __name__=='__main__':
    SCOPE='5d6554ee8732a408fc9da6a736f320297041a533fa39723cd77b1f2ab39a798e'
    main()
