"""Additional shape-only test. Modulation channel defines boundaries, never the score."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.ndimage import uniform_filter1d
import argparse,io,zlib,json,math
from sources import digest,save
from pack_trap import ROOT,N

L=1400
H=400
M=300
def turn(x):
    assert x.shape==(M,L) and np.isfinite(x).all()
    a,b,c=x[:,:-2*H],x[:,H:-H],x[:,2*H:]
    # 1 for strict extremum, half for any central tie.
    result=2*((b>a)&(b>c)|(b<a)&(b<c)).astype(int)+((b==a)|(b==c)).astype(int)
    return int(result.sum())
def arms(m):
    y=uniform_filter1d(m.astype(float),size=101)
    lo,hi=np.quantile(y,[.05,.95])
    assert hi>lo
    high=y>(hi+lo)/2
    edges=np.flatnonzero(high[1:]!=high[:-1])+1
    a,b=edges[:-1],edges[1:]
    out=[]
    for flag in (False,True):
        keep=(high[a]==flag)&(b-a>=1700)
        centers=((a+b)//2)[keep][:M]
        if len(centers)!=M:return
        out.append(centers[:,None]+np.arange(-L//2,L//2))
    return out
def scores(v):
    raw=zlib.decompress((ROOT/(str(v['offset'])+'.deflate')).read_bytes(),-15)
    assert digest(raw)==v['raw_sha']
    z=np.load(io.BytesIO(raw),allow_pickle=False)[:N]
    idx=arms(z[:,1])
    if idx is None:return dict(id=v['bit_sha'],amp=v['amp'],counts=None)
    counts=[turn(z[i,0]) for i in idx]
    return dict(id=v['bit_sha'],amp=v['amp'],counts=counts)
def forecast(amp):
    def p(u):return .5+math.asin((1-math.exp(-u*H/1200))/2)/math.pi
    return p(1+amp)-p(1)

def evaluate(series):
    rows=json.loads((ROOT/(series+'.key')).read_text())
    with ProcessPoolExecutor(max_workers=4) as pool:
        data=list(pool.map(scores,[v for v in rows if v['amp']]))
    summary={}
    for amp in (10,1):
        g=[u['counts'] for u in data if u['amp']==amp and u['counts'] is not None]
        if g:
            a,b=np.asarray(g,dtype=float).T/(2*M*(L-2*H))
            summary[str(amp)]=dict(valid=len(g),correct=int((b>a).sum()),low=float(a.mean()),
                high=float(b.mean()),median_diff=float(np.median(b-a)),mean_diff=float((b-a).mean()),
                forecast=forecast(amp),quantitative=bool(len(g)==27 and abs((b-a).mean()-forecast(amp))<=.03))
        else:summary[str(amp)]=dict(valid=0,correct=0,quantitative=False)
    save(series+'_ordinal.json',dict(summary=summary,data=data))
    print(summary)
def check():
    rng=np.random.default_rng(721)
    x=rng.integers(-50,50,(M,L))
    assert turn(x)==turn(-x**3)==turn((np.arange(M)+1)[:,None]*x+np.arange(M)[:,None])
    for a in [10,1]:
        print(a,forecast(a))
    i=arms(np.tile(np.r_[np.zeros(2000),np.ones(2000)],302))
    assert i[0].shape==(M,L) and i[1].shape==(M,L)
    print('PASS: ordinal test and plateau extraction')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('series',nargs='?',choices=['repeat','first'])
    s=p.parse_args().series
    if s:evaluate(s)
    else:check()
