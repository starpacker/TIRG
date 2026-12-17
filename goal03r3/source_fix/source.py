"""Separate the auxiliary Gaussian laws and recompute the partition endpoints.
Only the original static integration seeds are used. No physical proposals.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from hashlib import sha256
import numpy as np
import sys,subprocess
base=Path(__file__).resolve().parents[1]
root=base.parent
modes=np.array([k for k in product(range(-3,4),repeat=3) if sum(t*t for t in k)<=9])
K=9*np.sum(modes**2,axis=1)
def gaussian(rng,n,mass):
    u=rng.standard_normal((n,123))
    z=np.zeros((n,123),complex)
    z[:,:61]=(u[:,:61]+1j*u[:,62:])/np.sqrt(2)
    z[:,61]=u[:,61]
    z[:,62:]=np.conj(z[:,60::-1])
    return z/np.sqrt(K+mass)

def law18():
    folder=root/'goal03r18'
    for row in (folder/'freeze.sha256').read_text().splitlines():
        h,name=row.split()
        data=(root/name).read_bytes()
        assert any(sha256(x).hexdigest()==h for x in (data,data.replace(b'\r\n',b'\n'))),name
    path=folder/'gibbs.npy'
    w=np.load(path,mmap_mode='r')[:,0]
    seed=int((folder/'seed.txt').read_text('ascii').strip(),16)
    rng=np.random.default_rng(seed)
    assert len(w)==2**20 and 0<w.min()<w.max()<4.49
    # Decode a fixed subset from the first and last batches using a 15^3 FFT.
    high=0.
    for j in range(128):
        if j not in (0,127):
            rng.standard_normal((8192,123))
            continue
        z=gaussian(rng,8192,2)
        for b in (0,8128):
            a=np.zeros((64,15,15,15),complex)
            a[(slice(None),*modes.T)]=z[b:b+64]
            x=np.fft.ifftn(a,axes=(1,2,3),norm='forward')
            assert np.max(abs(x.imag))<1e-13
            val=np.exp(np.mean(x.real**2/2-x.real**4/24,axis=(1,2,3)))
            pos=8192*j+b
            high=max(high,np.max(abs(val-w[pos:pos+64])))
    assert high<1e-11
    # Reassemble the two partition events without importing any clock file.
    N=len(w)
    def ceil(u):
        a=np.ceil(u*2**48).astype(np.int64)
        assert abs(a).max()<2**52
        return F(sum(int(x) for x in a),N*2**48)
    err=F('1e-7')
    sq=ceil(w*w)+2*err*F(float(np.max(w)))+err**2+F('1e-14')
    t=F('.0008')
    pad=err+t*(sq+F('20.1'))/2+9/(t*N)
    lo=-ceil(-w)-pad
    hi=ceil(w)+pad
    assert F('1.273945')<lo<hi<F('1.312916')
    print('18 precision K+2, 256 static FFT max difference',float(high))
    print('18 original two partition events',float(lo),float(hi),sha256(path.read_bytes()).hexdigest())
    from math import prod
    def ratio(mass):
        return prod((int(k)+F(mass))/(int(k)+2) for k in K)
    assert lo**2*ratio(1)>F('.19085')**2
    assert F('.61713520')**2<lo**2*ratio('1.6')<hi**2*ratio('1.6')<F('.63601388')**2
    print('partition K+1 > .19085; K+1.6 strictly between .61713520 and .63601388')

def law22():
    folder=root/'goal03r22'
    sys.path.insert(0,str(folder))
    import sharp
    assert np.array_equal(sharp.k,K) and np.all(sharp.q==K+2.974)
    seed=int((folder/'seed.txt').read_text('ascii').strip(),16)
    high=0.
    for j in range(352):
        key=np.random.SeedSequence(seed,spawn_key=(j,))
        x=gaussian(np.random.default_rng(key),512,2.974)
        x[:,61]+=.824
        y=sharp.sample(np.random.default_rng(key),512)
        high=max(high,np.max(abs(x-y)))
    assert high<1e-14
    print('22 shifted Gaussian, 352x512 nodes maximum absolute difference',float(high))

def weak():
    sys.path.insert(0,str(base/'weakdual'))
    import longrun as w
    assert np.array_equal(w.K,K) and np.array_equal(w.q,K+2)
    rng=lambda:np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([w.seed,0])))
    X=gaussian(rng(),128,2)
    Y=w.inputs(rng(),128)[0]
    assert np.max(abs(X-Y))<1e-14
    print('weakdual precision K+2 confirmed',float(np.max(abs(X-Y))))

def pupil():
    sys.path.insert(0,str(base/'pupil'))
    import tilt
    assert np.array_equal(tilt.K,K)
    for jets,s,n in [(True,11950239898624842766390,64),(False,61955669348125130997,128)]:
        rng=lambda:np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([s,0])))
        x=tilt.draw(rng(),n,jets)
        if jets:x=x[0]
        y=gaussian(rng(),n,2)
        assert np.max(abs(x[:,:123]-y))<1e-14
        print('pupil',jets,'precision K+2 confirmed',float(np.max(abs(x[:,:123]-y))))

def zero():
    sys.path.insert(0,str(base/'zero'))
    import bounds,center
    bounds.field()
    _,tau,omega=bounds.static()
    assert tau<bounds.R('.145') and omega<bounds.R('.051')
    seed=int((base/'zero/seed.txt').read_text('ascii').strip(),16)
    def rng():return np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(0,)))
    u=gaussian(rng(),512,1.6)
    x,y=center.pair(rng(),256)
    q=1.6+K
    d=max(np.max(abs(x-u[:256])),np.max(abs(y-(1-.001*q)*x-np.sqrt(.002*q)*u[256:])))
    assert d<1e-14
    print('zero static double Gaussian K+1.6 confirmed',float(d))

def risk():
    from mpmath import iv
    iv.dps=45
    e=lambda n:iv.exp(-iv.mpf(n))
    events=dict(
        fresh=12808*e(17),partition=2*e(9),
        weakdual=8008*e(17)+2*e(9)+7616*e(18)+32*e(13),
        pupil=6*e(10)+4*3*272*8*e(18),
        zero=2*e(9),weighted=e(9),
        bridge=2*e(11)+208*e(14)+2380*e(16))
    for k,x in events.items():print(k,x.b)
    print('sum of listed components only',sum(events.values()).b)
    print('22 separate, one fixed coefficient', (e('9.5')+245*e(13)).b)

if __name__=='__main__':
    jobs={'partition':law18,'stationary':law22,'forward':weak,'back':pupil,'zero':zero,'risk':risk}
    if len(sys.argv)==1:
        def effective(a,b):return F(a)-F(b)/6
        assert effective('1.55','1.65')==F('1.275')
        assert effective('1.6','3.6')==F(1)
        print('053 and replacement precisions',F('1.275'),F(1),flush=True)
        for k in jobs:subprocess.run([sys.executable,'-B','-X','utf8',__file__,k],check=True)
    else:
        jobs[sys.argv[1]]()
        assert not set(sys.modules).intersection({'calendar_bound','law','replay'})
