"""Read-only recreation of the archived passive Gibbs indices and observables."""
from pathlib import Path
import hashlib,sys,time
import numpy as np
here=Path(__file__).resolve().parent
base=here.parents[1]
source=(here.parent/'gibbs_fix/draw.py').read_text('utf-8-sig').split('def batch(')[0]
ctx={'__name__':'historical_engine','__file__':str(here/'scan_moment.py')}
exec(source,ctx)
force=ctx['force']
n=16384
blocks=512
guard=1e-10
scale=10**13
def frozen():
    assert __debug__
    for line in (here/'freeze.sha256').read_text('utf-8-sig').splitlines():
        sig,name=line.split()
        assert hashlib.sha256((here/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==sig,name
def moment(x):
    packed=np.ascontiguousarray(x.view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
    raw=np.zeros((len(x)//8,7,8))
    links=ctx['links']
    ctx['fn'](len(x)//8,packed.ctypes.data,links.ctypes.data,len(links),ctx['K'].ctypes.data,raw.ctypes.data)
    return raw.transpose(1,0,2).reshape(7,len(x))
def fft(x):
    k=force.wave.T
    a=np.zeros((len(x),13,13,13),complex)
    a[(slice(None),*k)]=x
    def inv(v):return np.fft.ifftn(v,axes=(1,2,3),norm='forward').real
    def band(v):return np.fft.fftn(v,axes=(1,2,3),norm='forward')[(slice(None),*k)]
    def grad(d):
        v=a.copy()
        v[(slice(None),*k)]*=3j*d
        return inv(v)
    r=inv(a)
    g=sum(grad(d)**2 for d in k)
    def avg(v):return v.mean((1,2,3))
    vals=[avg(r*r),avg(r*r+g),avg(r**4),avg(g*g),(abs(band(g))**2).sum(1)]
    for t in (1.48,2.28):
        p=band(g-t*r*r-(114-3.36*t))
        vals.append((abs(p)**2).sum(1))
    return np.stack(vals)
def prices(field):
    t=np.maximum(field[-2],field[-1])
    raw=1.0002*1e-7*t+5001e-7*(.092**3/.12)**2
    return np.ceil((raw+guard)*scale).astype('int64')
def pilot():
    ctx['prepare']()
    import scipy.fft as ft
    Z=np.load(base/'research051/dev.npy')
    x=ft.fftn(ft.irfftn(Z,s=(13,)*3,axes=(1,2,3),norm='forward'),axes=(1,2,3),norm='forward')[(slice(None),*force.wave.T)]
    x=np.ascontiguousarray(x)
    start=time.time()
    for _ in range(4):field=moment(x)
    d=time.time()-start
    direct=fft(x)
    err=np.max(abs(field-direct)/(1+direct),axis=1)
    assert err.max()<1e-10
    T=prices(field)/scale
    print('512 dev, seconds, independent seven errors',d/4,err)
    print('heuristic max, mean, second, gamma',T.max(),T.mean(),np.mean(T*T),np.mean(np.maximum(0,T-.00035)**2))
def one(j,total,digest):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([ctx['seed'],j])))
    chunks=[];count=0;gap=1.;check=hashlib.sha256();err=0.
    for i in range(0,total,1024):
        assert count<n
        z=rng.standard_normal((1024,123))
        w=z[:,:61]+1j*z[:,62:]
        x=np.column_stack([w,z[:,61]*np.sqrt(2.),w[:,::-1].conj()])/np.sqrt(2*(force.K+1.6))
        t=moment(x)
        B,R,V,W,D=t[:5]
        Z=rng.random(len(B))
        d=V/24-.3*B+.54
        diff=np.exp(-d)-Z
        assert (d>=0).all() and np.isfinite(t).all() and (t>=0).all() and np.all(W>=D)
        gap=min(gap,abs(diff).min())
        assert gap>1e-12
        ix=np.flatnonzero(diff>0)[:n-count]
        if count==0:
            raw=fft(x[ix[:2]])
            err=np.max(abs(raw-t[:,ix[:2]])/(1+raw))
            assert err<1e-10
        check.update(np.asarray(ix+i,dtype='<i8').tobytes())
        chunks.append(t[:,ix])
        count+=len(ix)
    assert count==n
    field=np.concatenate(chunks,axis=1)
    B,R,V,W,D=field[:5]
    T=np.sqrt(D)/R
    a=np.ceil(1e10*T+100).astype(np.int64)
    b=np.ceil(1e10*.0000064*D+100).astype(np.int64)
    c=np.ceil(1e10*.0000064*W+100).astype(np.int64)
    check.update(np.array([a,b,c],dtype='<i8').tobytes())
    assert check.hexdigest()==digest,(j,digest,check.hexdigest())
    p=prices(field)
    assert np.all(p>0)
    key=hashlib.sha256(p.astype('<i8').tobytes()).hexdigest()
    assert scale%100000==0
    strike=35*scale//100000
    return (j,key,digest,repr(float(gap)),repr(float(err)),max(map(int,p)),
            sum(map(int,p)),sum(int(x)**2 for x in p),sum(max(0,int(x)-strike)**2 for x in p))
def run():
    frozen()
    ctx['prepare']()
    now=time.time()
    with np.load(here.parent/'gibbs_fix/fields_512.npz') as old:
        assert old['j'].tolist()==list(range(512))
        rows=[]
        for j in range(blocks):
            row=one(j,int(old['total'][j]),old['sha'][j])
            rows.append(row)
            if j%8==7:print('blocks and seconds',j+1,round(time.time()-now,2),flush=True)
    raw=''.join(','.join(map(str,r))+'\n' for r in rows).encode('ascii')
    file=here/'prices.csv'
    if file.is_file():assert file.read_bytes().replace(b'\r\n',b'\n')==raw
    else:file.write_bytes(raw)
    print('checked fields',n*blocks,'elapsed',time.time()-now,'min gap',min(float(r[3]) for r in rows),'peak discrepancy',max(float(r[4]) for r in rows))
if __name__=='__main__':
    if sys.argv[1:]==['pilot']:pilot()
    else:run()
