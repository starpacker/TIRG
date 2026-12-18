"""Single-time Gibbs subset counts. No physical transitions or movie draw."""
from pathlib import Path
import sys,os,csv,hashlib
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[key]='1'
from mpmath import iv
iv.dps=48
R=iv.mpf
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'goal03r3/gate_moment'))
import verified
scan=verified.scan
import numpy as np
from scipy.fft import fftn,ifftn
edges=np.array([500,550,600,625,675,725,784,875,961,1120,1296,1450])
wave=scan.force.wave
zero=np.flatnonzero(scan.force.K==0).item()
assert zero==61
vis=[(1,0,0),(1,1,0),(1,2,0),(2,1,0)]
hide=np.array([tuple(x) not in vis and tuple(-x) not in vis for x in wave])
assert hide.sum()==115 and hide[zero]
def direct(x):
    i,j=np.where(((wave[:,None,:]+wave[None,:,:])**2).sum(-1)<=9)
    t={tuple(k):m for m,k in enumerate(wave)}
    a=np.zeros((len(x),123),complex);b=a.copy()
    for u,v in zip(i,j):
        k=t[tuple(wave[u]+wave[v])]
        z=x[:,u]*x[:,v]
        a[:,k]+=(-9*int(wave[u]@wave[v]))*z
        b[:,k]+=z
    return a,b
def project(x,check):
    n=len(x)
    k=(slice(None),*wave.T)
    A=np.zeros((n,13,13,13),complex)
    def inv(a):
        A[k]=a
        return ifftn(A,norm='forward',axes=(1,2,3),workers=1).real
    def freq(y):
        return fftn(y,norm='forward',axes=(1,2,3),workers=1)[k]
    q=inv(x)
    g=sum(inv(x*(3j*d))**2 for d in wave.T)
    a,b=freq(g),freq(q*q)
    err=0.
    if check:
        u,v=direct(x[:2])
        err=max(abs(a[:2]-u).max(),abs(b[:2]-v).max())
        assert err<1e-10
    a[:,zero]-=114
    b[:,zero]-=3.36
    def norm(w):return (np.abs(w)**2).sum(axis=1)
    T=1.0002e-7*np.maximum(norm(a-1.48*b),norm(a-2.28*b))+5001e-7*(.092**3/.12)**2
    a,b=a[:,hide],b[:,hide]
    t=np.clip((a.conj()*b).sum(1).real/norm(b),1.48,2.28)
    lo=1e-7*np.maximum(0,np.sqrt(norm(a-t[:,None]*b))-.092**3/.12)**2
    return T,lo,err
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
    pick=(trial>=.000499)&(trial<=.001451)&(B*.092**4/16000<=2e-8-1e-11)
    ids=np.flatnonzero(pick)
    counts=np.zeros(len(edges)-1,dtype=np.int64)
    err=0.
    bits=hashlib.sha256()
    for i in range(0,len(ids),128):
        ix=ids[i:i+128]
        T,h,e=project(x[ix],i==0)
        err=max(err,e)
        assert np.max(abs(T+1e-10-trial[ix]))<1e-12
        ok=(T[:,None]>1e-6*edges[:-1]+1e-9)&(T[:,None]<1e-6*edges[1:]-1e-9)&(h[:,None]>=.75*T[:,None]+1e-9)
        counts+=ok.sum(0)
        bits.update(np.column_stack([ix,ok]).astype('<i4').tobytes())
    print('block',j,'sha',bits.hexdigest(),'err',round(err,13),'counts',*counts,flush=True)
    return counts
def lower(k,n):
    if k==0:return 0
    u=R(int(k))/int(n)
    lo=0;hi=10**9
    while hi>lo+1:
        i=(lo+hi)//2
        p=R(i)/10**9
        if p<u and int(n)*(u*iv.log(u/p)+(1-u)*iv.log((1-u)/(1-p)))>32:lo=i
        else:hi=i
    return lo
def main():
    assert __debug__ and hashlib.sha256((here/'scope.md').read_bytes().replace(b'\r\n',b'\n')).hexdigest()==SCOPE
    verified.verify()
    scan.ctx['prepare']()
    with np.load(scan.here.parent/'gibbs_fix/fields_512.npz') as a:
        with (scan.here/'prices.csv').open() as f: rows=list(csv.reader(f))
        counts=sum(one(j,int(a['total'][j]),a['sha'][j],rows[j][1]) for j in range(16))
    assert 11*iv.exp(-32)<R('1.4e-13')
    print('total',*counts)
    print('probability_lower_1e-9',*[lower(k,16*scan.n) for k in counts])
if __name__=='__main__':
    SCOPE='56abde676298a3753a97ed726badc2f84c89908e02bebe6ee739421d90e52ef9'
    main()
