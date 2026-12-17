"""Read-only audit of the archived signed mean, censored ranks and one-row tails."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
from math import exp
import sys,os,tempfile
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from scipy.special import ndtri
from scipy.stats import binom
here=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(here))
import tailprice as stored
import retest
tmp=Path(tempfile.gettempdir())
n=4194304
ranks=(1,2,4,8,16,32,64,128)
caps=(80000,240000,40000,120000,12000,36000)

def archived():
    count=0
    for name in ('freeze.sha256','centers.sha256'):
        for row in (here/name).read_text().splitlines():
            digest,file=row.split()
            data=(here/file).read_bytes()
            if Path(file).suffix not in ('.npz','.npy'):data=data.replace(b'\r\n',b'\n')
            assert sha256(data).hexdigest()==digest
            count+=1
    print('predeclared file digests',count)

def central(blocks):
    with np.load(here/'main.npz') as z:
        data={k:z[k] for k in z.files}
    assert np.array_equal(data['j'],np.arange(128))
    assert len(set(data['sha']))==128 and data['lo'].shape==(128,6)
    if blocks:
        for j in range(128):
            with np.load(tmp/'pupil_central_1216'/f'centers_{j:03d}.npz') as part:
                assert all(np.array_equal(data[k][j],part[k]) for k in data)
        print('main block records matched',128)
    q=[]
    for arr,cap in zip(data['lo'].T,caps):
        assert all(abs(int(y))<10*32768*(1<<44) for y in arr)
        q.append((10-F(sum(map(int,arr)),1<<44))*F(20*cap,19*n))
    print('ambiguous gate rows',sum(map(int,data['bad'])))
    return q

def top128(blocks):
    with np.load(here/'tails_256.npz') as z:
        data={k:z[k] for k in z.files}
    top,idx=data['top'],data['idx']
    assert top.shape==idx.shape==(128,3,272)
    assert np.isfinite(top).all() and np.min(np.diff(top,axis=0))>=0
    assert idx.min()>=0 and idx.max()<n and np.min(np.diff(np.sort(idx,axis=0),axis=0))>0
    assert len(set(data['sha']))==256
    if blocks:
        selected=idx//16384
        bottom=top[0]
        for j in range(256):
            with np.load(tmp/'pupil_tube_1216'/f'part_{j:03d}.npz') as a:
                assert int(a['j'])==j and str(a['sha'])==data['sha'][j]
                old=a['top']
                ptr=a['idx']
                assert np.isfinite(old).all() and np.min(np.diff(old,axis=0))>=0
                assert ptr.min()>=0 and ptr.max()<16384 and np.min(np.diff(np.sort(ptr,axis=0),axis=0))>0
                # Verify each surviving label and check every omitted value against the common cutoff.
                u,v,w=np.nonzero(selected==j)
                hits=ptr[:,v,w]==idx[u,v,w]%16384
                assert np.all(hits.sum(axis=0)==1)
                row=hits.argmax(axis=0)
                assert np.array_equal(old[row,v,w],top[u,v,w])
                old[row,v,w]=0
                assert np.all(old<=bottom)
        print('tail block records matched',256)
    with np.load(here/'extra_256.npz') as extra:
        rows=extra['rows']
        vals=extra['maxima']
        assert len(set(rows))==len(rows)>0
        assert vals.shape==(len(rows),3,272) and np.isfinite(vals).all() and vals.min()>0
    second=top.copy()
    for row,price in zip(rows,vals):
        i,j,k=np.nonzero(idx==row)
        second[i,j,k]=np.minimum(price[j,k],second[i,j,k])
    dummy=np.broadcast_to(top[0],top.shape)
    second=np.sort(np.concatenate((dummy,second)),axis=0)[128:]
    assert np.array_equal(second,retest.ceiling(256,top,idx))
    print('optional rows, changed rank entries',len(rows),np.sum(second!=top),flush=True)
    return top,second,data['t'],data['scale']

def sphere(t,s,second):
    # Use the interval probability routine, then check by an independent
    # quadrature of the *continuous* distance bound, diagnostic only.
    p=stored.probs(256,t,s,second)
    raw=p[:,0]
    assert np.all(binom.cdf(np.array(ranks)-1,n,raw)<exp(-18))
    z=ndtri(p[:,1:]); scale=s[None,1:]
    d,w=np.polynomial.legendre.leggauss(96)
    x=np.zeros_like(z)
    for u,v in zip((d+1)/2,w/2):
        r=u*t[None,1:]
        g=np.exp(-(r/scale)**2)
        if second:g*=1-(1-g)**64
        x+=v*g*np.exp(-.5*(z+r)**2)/np.sqrt(2*np.pi)
    ratio=(p[:,1:]+x*t[None,1:])/raw[:,None]
    print('retest, min transfer ratio',second,ratio.min(),flush=True)
    assert ratio.min()>.999999999
    return p

def layer(values,prob,j,cap):
    # Integrate by parts over unique thresholds, including the remote price
    # as a final optional cutoff. Use exact binary fractions throughout.
    alpha=2 if j<2 else 1
    far=F(5*10**15)/F('1.273') if j<2 else F(12729*10**11)/F('1.313')
    curve={F(0):F(1)}
    for v,p in zip(values,prob):
        for k,i in enumerate(ranks):
            for value,price in zip(v[-i,j],p[k]):
                y=max(F(),F(float(value))**alpha-cap)
                curve[y]=min(curve.get(y,F(1)),F(float(price)))
    # Writing increments as (mass decrease) * threshold and a terminal
    # mass times the last threshold is equivalent to integrating survival.
    mass=F(1)
    s=F(0)
    best=far
    for y,q in sorted(curve.items()):
        if q>=mass:continue
        s+=(mass-q)*y
        mass=q
        best=min(best,s+mass*(far+y))
    return best+far*F('1.301e-34')

def run(blocks=False):
    archived()
    main=central(blocks)
    top,revised,t,s=top128(blocks)
    pp=[sphere(t,s,k) for k in (False,True)]
    values=[top,revised]
    full=[]
    for j in range(3):
        options=[]
        for slot in (2*j,2*j+1):
            d=layer(values,pp,j,caps[slot])
            options.append(d+main[slot])
            print('column, cap, center, tail, total',j,caps[slot],float(main[slot]),float(d),float(options[-1]),flush=True)
        full.append(min(options))
    known=stored.calculate([(x,y,z) for x,y,z in zip(('old','new'),values,pp)],False,main=main)
    assert full==known
    assert full[2]<0 and min(full[:2])>0
    print('even, odd micro^2 and signed micro',*map(float,full))
    for label,risk in [('pupil',6*exp(-10)+4*3*272*8*exp(-18)),('weakdual',8008*exp(-17)+2*exp(-9)+7616*exp(-18)+32*exp(-13))]:
        print('predeclared risk',label,risk)
    f=(full[2]+F('.106401'))**2/(64*(319000*full[0]+709000*full[1]))
    print('required weighted forward squared, RMS',float(f),float(f)**.5)

if __name__=='__main__':run('--blocks' in sys.argv)
