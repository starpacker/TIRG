"""The scoring program receives a flat directory of anonymous equal-length bit strings only."""
import argparse,hashlib,math,json
import numpy as np
from pathlib import Path
from scipy.special import betaln
from scipy.fft import rfft
from concurrent.futures import ProcessPoolExecutor

N=3_000_000
FS=100_000
LO,HI=3800,9400
PHASE=24
# Two windows, all integral periods, all orientations (two-sided mixture).
TESTS=63*201*(HI-LO+1)*2*PHASE
CUT=math.log(TESTS/.01)
def spectrum(y):
    a=np.abs(rfft(y.astype(np.float64)-y.mean()))**2
    left=math.ceil(N/HI)
    right=math.floor(N/LO)
    s=a[left:right+1]
    peaks=np.argsort(-s,kind='stable')[:5]
    peak=float(s[peaks[0]])
    ratio=peak/max(float(np.median(s)),1e-200)
    ks=set()
    for j in peaks:
        # Include all integer periods compatible with +/- 1.5 Fourier bins.
        nu=int(j)+left
        ks.update(range(max(LO,int(N/(nu+1.5))),1+min(HI,math.ceil(N/(nu-1.5)))))
    return sorted(ks),int(peaks[0]+left),ratio

def score(s,ks):
    best=None
    for p in ks:
        m=(N-p)//p
        t=np.arange(PHASE,dtype=np.int64)[:,None]*p//PHASE+np.arange(m)[None,:]*p
        # Left/right reflected halves, or the middle half of each half.
        for mode in [0,1]:
            j=(p//8)*mode
            l=p//2-j
            D=(s[t+l]-s[t+j])-(s[t+p-j]-s[t+p-l])
            A=(D>0).sum(axis=1)
            B=(D<0).sum(axis=1)
            L=(A+B)*math.log(2)+betaln(A+1,B+1)
            i=int(L.argmax())
            if best is None or L[i]>best['log_e']:
                best=dict(period=p,phase=i,mode=mode,left=int(A[i]),right=int(B[i]),
                          cycles=m,log_e=float(L[i]))
    # Exact E=2^m/((m+1) binomial(m,a)), m non-tied cycles. No floating decision.
    a,b=best['left'],best['right']
    best['on']=(1<<(a+b))>=100*TESTS*(a+b+1)*math.comb(a+b,a)
    return best

def analyze(path):
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==path.stem and len(raw)==N//8
    b=np.unpackbits(np.frombuffer(raw,dtype=np.uint8),bitorder='little')
    ks,bin_no,ratio=spectrum(b)
    cum=np.empty(N+1,dtype=np.int32)
    cum[0]=0
    np.cumsum(b,out=cum[1:])
    e=score(cum,ks)
    return dict(id=path.stem,**e,fft_bin=bin_no,fft_ratio=round(ratio,6),fft_on=bool(ratio>=35))
if __name__=='__main__':
    q=argparse.ArgumentParser()
    q.add_argument('folder',type=Path)
    q.add_argument('out',type=Path)
    q.add_argument('--jobs',type=int,default=4)
    a=q.parse_args()
    paths=sorted(a.folder.glob('*.bits'))
    assert len(paths)==63
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        results=list(pool.map(analyze,paths))
    a.out.write_text(json.dumps(dict(tests=TESTS,cut=CUT,results=results),indent=2,allow_nan=False)+'\n')
    print('sealed predictions',hashlib.sha256(a.out.read_bytes()).hexdigest())
