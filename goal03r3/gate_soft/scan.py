"""Reconstruct all seven signed statistics and every trigger sphere.
Only old accepted initial fields. No new proposal or physical trajectory.
"""
from majorant import *
import json,sys,time,hashlib
sys.path.insert(0,str(base/'research053'))
import replay
radii=tuple(range(0,51,2))+(55,60,65,70,75,80,85,90,95,100,110,120,130,145,160,180,200,230,260,300,350,400)
margin=.00005
units=10**6
def check_freeze():
    assert __debug__
    for line in (here/'freeze.sha256').read_text('utf-8-sig').splitlines():
        dig,p=line.split()
        assert hashlib.sha256((here/p).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==dig,p
def audit_dft(z,Kf=K):
    # Independent dense synthesis and analysis on the real lattice.
    ix=(mask & ((Kf[2]+.01*Kf[1]+.0001*Kf[0])>0))
    abc=np.stack(np.nonzero(ix),axis=1)
    assert abc.shape==(61,3)
    modes=Kf[:,ix].T/3
    assert np.max(abs(modes-np.rint(modes)))<1e-13
    sites=np.indices((13,)*3).reshape(3,-1)
    F=np.exp(2j*np.pi/13*(np.rint(modes)@sites))
    a=np.r_[z[0,0,0].real,2*z[ix].real,-2*z[ix].imag]
    B=np.vstack((np.ones((1,F.shape[1])),F.real,F.imag))
    d=np.r_[1,Q[ix],Q[ix]]
    def synth(y):return y@B
    def project(y):
        coeff=B@y/len(y)
        coeff[1:]*=2
        return coeff
    x=synth(a)
    Gk=d*a+project(x*x*x)/6
    G=synth(Gk)
    r=-.001*G
    m=x+r
    Qm=synth(d*(a-.001*Gk))
    d3=x**3-m**3-3*.246*m
    L=np.mean(.001*G+.5*((synth(d*a)-Qm)*x*x+Qm*(x*x-m*m))-13.113*m+d3/6)
    def norm(y):return np.linalg.norm(y)/np.sqrt(len(y))
    return np.array([abs(np.mean(G+G*x*x/2)),abs(L),abs(np.mean(x*r*r)+.246*np.mean(x)),
           abs(np.mean(r**3)+.738*np.mean(r)),norm(m*m-x*x),norm(d3),norm(Qm*m)])
def one(j):
    with np.load(base/f'research053/block{j:03}.npz') as data:
        replay.g.bit_generator.state=json.loads(data['before'].item())[0]
        ids=data['ids']; total=int(data['total'])
        assert len(ids)==4096 and np.all(np.diff(ids)>0) and min(ids)>=0 and max(ids)<total
        X=np.load(base/f'research162/state{j:03}.npy').T
        assert X.shape==(12,4096) and np.all(np.isfinite(X)) and np.all(X>0)
        assert X[4].max()<15 and X[1].max()**4<525 and X[7].max()<125 and X[10].max()<650
        S=[]; err=ref=0.
        for i in range(0,total,512):
            old=replay.sample(min(512,total-i))
            selected=old[ids[(ids>=i)&(ids<i+len(old))]-i]
            if not len(selected):continue
            if not S:ref=audit_dft(selected[0])
            val,rr=stats(selected)
            n=np.searchsorted(ids,i)
            err=max(err,abs(rr-X[[0,5,7],n:n+len(selected)]).max())
            S.append(val)
        assert replay.g.bit_generator.state==json.loads(data['after'].item())[0]
        S=np.hstack(S)
        assert S.shape==(7,4096) and np.all(np.isfinite(S)) and S.min()>=0
        dif=abs(S[:,0]-ref).max()
        assert err<1e-8 and dif<1e-8
    values=[]
    for r in radii:
        v=enclosure(X,S,r/100)
        rounded=np.ceil((v+margin)*units).astype('int64')
        assert min(rounded)>0 and max(rounded)<2**31
        if not r:centers=rounded.astype('int32')
        values.append(int(rounded.max()))
    key=hashlib.sha256(np.ceil(S*10**7).astype('<i8').tobytes()).hexdigest()
    return centers,(j,key,repr(float(err)),repr(float(dif)),*values)
def build():
    check_freeze()
    T=[]; rows=[]
    started=time.time()
    for j in range(96):
        val,row=one(j)
        rows.append(row)
        T.append(val)
        if j%4==3:print('blocks, elapsed seconds',j+1,round(time.time()-started,2),flush=True)
    a=np.array(T)
    path=here/'spheres.csv'
    hdr='block,signed_sha,center_error,DFT_error,'+','.join('r'+str(r) for r in radii)+'\n'
    text=(hdr+''.join(','.join(map(str,row))+'\n' for row in rows)).encode('ascii')
    file=here/'triggers.npz'
    if path.is_file():
        assert path.read_bytes().replace(b'\r\n',b'\n')==text
    else:path.write_bytes(text)
    if file.is_file():
        with np.load(file) as sh:assert np.array_equal(a,sh['trigger'])
    else:np.savez_compressed(file,trigger=a)
    print('maximum errors',max(float(row[2]) for row in rows),max(float(row[3]) for row in rows))
    print('maximum rounded center trigger',a.max())
    print('trigger matrix SHA',hashlib.sha256(a.astype('<i4').tobytes()).hexdigest())
if __name__=='__main__':build()

