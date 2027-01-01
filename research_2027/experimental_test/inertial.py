"""Post hoc sensitivity to odd variables. No effect on the frozen decisions."""
from pathlib import Path
import sys,math,json
import numpy as np
import frozen as f
from motor_reader import load_motor

LAM=np.array([.1,.25,.5,.75,.9,.99])
M=len(LAM)*(102*199+802*2000001*4999)
CUT=math.log(M/.01)

def kappa_to_memory(z):
    # Find the inverse of exp(-u/2 + asinh(u/(2*pi))) by bracketing above.
    a=np.zeros_like(z)
    b=np.full_like(z,4096.)
    for i in range(50):
        m=(a+b)/2
        ok=(-m/2+np.arcsinh(m/(2*np.pi)))>=np.log(z)
        a=np.where(ok,m,a)
        b=np.where(ok,b,m)
    return b

def witness(b,kmax,dt):
    # FFT for discrete counts, followed by independent direct sums at selected candidates.
    n=len(b)
    m=1<<(n+kmax).bit_length()
    z=np.fft.rfft(2.*b-1,m)
    corr=np.fft.irfft(z.real**2+z.imag**2,m)[2:kmax+1]
    k=np.arange(2,kmax+1)
    d=(n-k-corr)/2
    assert np.max(np.abs(d-d.round()))<1e-4
    d=d.round()
    same=n-k-d
    L=(d[:,None]*np.log1p(LAM)+same[:,None]*np.log1p(-LAM))/k[:,None]
    kap=np.expm1((L-CUT)*(k/(n-k))[:,None])/LAM
    lo=kap.max(axis=1)
    keep=lo>0
    if not keep.any():return dict(ms=0.,free_ms=0.,general_ms=0.)
    assert (lo<1).all()
    gap=(k-1)*dt
    t=np.zeros_like(gap)
    t[keep]=gap[keep]/kappa_to_memory(lo[keep])
    free=np.zeros_like(gap)
    free[keep]=gap[keep]/(-np.log(lo[keep]))
    z=lo[keep]
    xx=(np.sqrt(1+32*z/(1+3*z))-1)/8
    general=np.zeros_like(gap)
    general[keep]=gap[keep]*xx*(4*z-(1+3*z)*xx)/(1+8*xx)
    a=int(general.argmax())
    i=int(t.argmax())
    j=int(free.argmax())
    for v in (i,j,a):
        assert int(np.count_nonzero(b[k[v]:]!=b[:-k[v]]))==int(d[v])
    return dict(general_ms=float(general[a]),general_k=int(k[a]),
        general_kappa=float(lo[a]),general_lam=float(LAM[kap[a].argmax()]),
        ms=float(t[i]),k=int(k[i]),gap_ms=float(gap[i]),kappa=float(lo[i]),
        lam=float(LAM[kap[i].argmax()]),flips=int(d[i]),n=n,
        free_ms=float(free[j]),free_k=int(k[j]),free_kappa=float(lo[j]))

def xw(x):
    c=max(-1000000,min(1000000,round(float(x.mean())*100)))
    return dict(center100=c,**witness(x>=c/100.,5000,.1))

def run(root,out):
    out=Path(out)
    ans=dict(M=M,CUT=CUT)
    for g in ('live','de'):
        grid=json.loads((out/(g+'_grid.json')).read_text())
        zipfile,_=f.archive(root,g)
        with zipfile:
            rows=[witness(f.decode(zipfile.read(a['file']))[0],200,5.) for a in grid]
        q=np.array([r['ms'] for r in rows])
        print(g,len(q),[int((q>j).sum()) for j in (0,.1,1.,5.,10.)],np.median(q),q.max())
        ans[g]=rows
    source=load_motor(Path(root)/'file2000res.npy.7z')
    for key in (20,29):
        x=np.ravel(source[key][0]).astype(float)
        full=xw(x)
        rows=[]
        for n in (10000,100000):
            for j in range(min(200,len(x)//n)):
                z=xw(x[j*n:(j+1)*n])
                rows.append(dict(start=j*n,n=n)|z)
        w=max(rows,key=lambda z:z['ms'])
        fixed=next((z for z in rows if z['n']==100000 and z['start']==3300000),None)
        print(key,full,w,fixed)
        ans[str(key)]=dict(full=full,best=w,positive=sum(z['ms']>0 for z in rows),number=len(rows),fixed=fixed)
    f.save(ans,out/'inertial.json')

if __name__=='__main__':
    run(*(sys.argv[1:] or ['data','out']))
