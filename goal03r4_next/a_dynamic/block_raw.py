"""Four-proposal information-loss diagnostic, archived single-field source only."""
import hashlib,csv
from counts import here,verified,scan,project,hide,wave,np,iv,R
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

    # D(r)=||F-114e0-r (Pi X^2-3.36e0)||^2.  Recover its coefficients
    # from the three archived evaluations. Remove each visible pair once.
    q0=D-228*(R0-B)+114**2
    y=(f[5]-q0)/1.48
    q2=((f[6]-q0)/2.28-y)/.8
    q1=y-1.48*q2
    for out in ((1,0,0),(1,1,0),(1,2,0),(2,1,0)):
        i,k=np.where((wave[:,None,:]+wave[None,:,:]==out).all(axis=2))
        ab=x[:,i]*x[:,k]
        a=ab@(-9*(wave[i]*wave[k]).sum(axis=1))
        b=ab.sum(axis=1)
        q2-=2*abs(b)**2
        q1+=4*(a.conj()*b).real
        q0-=2*abs(a)**2
    assert min(q2)>0
    t=np.clip(-q1/(2*q2),1.48,2.28)
    low=1e-7*np.maximum(0,np.sqrt(q0+t*(q1+t*q2))-.092**3/.12)**2
    assert np.isfinite(low).all()
    _,lo,err=project(x[:2],True)
    err=max(err,abs(lo-low[:2]).max())
    assert err<1e-10
    c=2*(low-1e-9)/1e-4
    v=np.clip(c,1,64)
    prices=np.floor(np.maximum(0,np.log(v)-1e-9)*1e10).astype('<i8')
    hits=(c<=1).astype('<i8')
    sha=hashlib.sha256(np.column_stack([prices,hits]).astype('<i8').tobytes()).hexdigest()
    print(j,sha,prices.sum(),hits.sum(),np.min(c),err,flush=True)
    return int(prices.sum()),int(hits.sum())
def main():
    assert __debug__ and hashlib.sha256((here/'block_scope.md').read_bytes().replace(b'\r\n',b'\n')).hexdigest()==SCOPE
    verified.verify()
    scan.ctx['prepare']()
    with np.load(scan.here.parent/'gibbs_fix/fields_512.npz') as a:
        with (scan.here/'prices.csv').open() as f: rows=list(csv.reader(f))
        counts=[one(j,int(a['total'][j]),a['sha'][j],rows[j][1]) for j in range(16,24)]
    print('total',8*scan.n,sum(x for x,y in counts),sum(y for x,y in counts))
if __name__=='__main__':
    SCOPE='b14fe15662a667e42d42a3709a6913da1411b264d311ff89dbe27446aa0cfd11'
    main()
