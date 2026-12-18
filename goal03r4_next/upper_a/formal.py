"""Frozen static integral. No proposals, physical paths or confirmation data."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import sys,time,json
from hashlib import sha256
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from project import compilefn,make,rows
here=Path(__file__).resolve().parent
params=(.85,1.75,4.6,.1,470,.09)
seed=9039228385026784602310297284318
N=1<<24
chunk=65536
batch=512
cap=61
scale=1<<44
base=here/'raw'
def initialize():
    global guards,point,fn
    a,point=rows.prepare()
    b,aux=compilefn()
    guards=(a,b)
    fn=make(aux,*params)
def evaluate(x):
    z=fn(x)
    assert np.all(np.isfinite(z))
    return x[0]*np.maximum(0.,np.minimum(z[:,3],np.max(z[:,:3],axis=1)))
def centers(j):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    for i in range(chunk//batch):
        yield rows.pair2(point(rows.field(rng,batch)))
def compute(j):
    y=np.concatenate([evaluate(data) for data in centers(j)])
    assert len(y)==chunk and np.isfinite(y).all() and np.all(y>=0)
    z=np.minimum(cap,y*(1+1e-6)+1e-8)
    lower=np.floor((np.log1p(-.95*z/cap)-2e-12)*scale).astype('<i8')
    return dict(j=j,seed=str(seed),n=len(y),lower=sum(map(int,lower)),mean=float(y.mean()),
                second=float(np.mean(y*y)),maximum=float(y.max()),hits=int((z>=cap).sum()),
                sha=sha256(lower.tobytes()).hexdigest())
def load(path,j):
    data=json.loads(path.read_text('utf8'))
    assert data['seed']==str(seed) and data['n']==chunk and data['j']==j and data['lower']<0
    return data
def save(j):
    path=base/('%03d.json'%j)
    if path.exists():
        load(path,j)
        return j,0.,0.
    start=time.perf_counter()
    cpu=time.process_time()
    data=compute(j)
    pending=path.with_suffix('.pending')
    pending.write_bytes((json.dumps(data,sort_keys=True)+'\n').encode())
    pending.replace(path)
    return j,time.perf_counter()-start,time.process_time()-cpu
def main():
    assert __debug__
    mode=sys.argv[1]
    if mode=='audit':
        initialize()
        for j in (0,119,255):
            result=compute(j)
            old=load(base/('%03d.json'%j),j)
            assert result==old
            print('match',j,result['sha'])
    elif mode=='formal':
        base.mkdir(exist_ok=True)
        start=time.perf_counter()
        total=0
        print('start',time.strftime('%Y-%m-%d %H:%M:%S %z'),sys.version.split()[0],np.__version__)
        with ProcessPoolExecutor(max_workers=4,initializer=initialize) as pool:
            for j,dt,ct in pool.map(save,range(N//chunk)):
                print('block',j,round(dt,3),round(ct,3),time.strftime('%H:%M:%S'),flush=True)
                total+=ct
        print('end',time.strftime('%Y-%m-%d %H:%M:%S %z'),'wall',time.perf_counter()-start,'cpu-worker',total)
    else:raise ValueError(mode)
if __name__=='__main__':main()
