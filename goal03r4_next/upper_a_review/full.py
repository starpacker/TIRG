"""All 2^24 frozen auxiliary static centers, with independently accumulated diagnostics."""
import os,sys,json,time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from hashlib import sha256
here=Path(__file__).resolve().parent
case=here.parent/'upper_a'
sys.path.insert(0,str(case))
from formal import initialize
import formal as src
import numpy as np
def cold(j):
    start=time.process_time()
    old=json.loads((case/'raw'/('%03d.json'%j)).read_text('utf8'))
    assert old['n']==65536 and int(old['seed'])==src.seed
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([int(old['seed']),j])))
    collected=[];terms=[];centers=[]
    for i in range(128):
        fields=src.rows.field(rng,512)
        data=src.rows.pair2(src.point(fields))
        w=data[0]
        z=src.fn(data)
        assert np.isfinite(z).all()
        p=np.minimum(z[:,3],z[:,:3].max(axis=1)).clip(0)
        collected.append(w*p)
        terms.append(z)
        centers.append(np.stack(data,axis=1))
    y=np.concatenate(collected)
    terms=np.concatenate(terms)
    W,A,m,v,o,w,q=np.concatenate(centers).T
    assert np.all(0<W) and max(W)<4.49
    assert np.all(A>0) and max(abs(m))<.999
    wr=W*A*(1+abs(m))
    assert max(wr)<6.04
    value=np.minimum(61,y*(1+1e-6)+1e-8)
    raw=np.log1p(-.95*value/61)
    lower=np.floor((raw-2e-12)*2**44).astype('<i8')
    # Any 65536 integer samples individually have absolute value <= 3*2^44.
    assert lower.min()>=-3*2**44
    assert sha256(lower.tobytes()).hexdigest()==old['sha']
    assert int(np.sum(lower,dtype=np.int64))==old['lower']
    assert np.max(y)==old['maximum'] and float(np.mean(y))==old['mean'] and np.mean(y*y)==old['second']
    assert int(np.sum(value>=61))==old['hits']
    exp_bound=raw.astype(np.longdouble)-np.log1p(-np.longdouble('.95')*value.astype(np.longdouble)/61)
    stats={'max_wr':wr.max(),'max_W':W.max(),'min_A':A.min(),'max_A':A.max(),'max_m':abs(m).max(),
           'min_v':v.min(),'max_v':v.max(),'max_abs_o':abs(o).max(),'max_abs_wj':(abs(w)+abs(q)).max(),
           'min_rsign':min(A*(1-abs(m))),'max_log_difference':abs(exp_bound).max(),
           'max_unweighted_U':np.minimum(terms[:,3],np.max(terms[:,:3],axis=1)).max()}
    return j,time.process_time()-start,{k:float(v) for k,v in stats.items()}
if __name__=='__main__':
    assert __debug__
    workers=int(sys.argv[1]) if len(sys.argv)>1 else 3
    start=time.perf_counter()
    print('start',time.strftime('%Y-%m-%d %H:%M:%S %z'),'workers',workers,'longdouble precision',np.finfo(np.longdouble).precision,flush=True)
    aggregate={};seconds=0.
    with ProcessPoolExecutor(max_workers=workers,initializer=initialize) as pool:
        for j,sec,d in pool.map(cold,range(256)):
            seconds+=sec
            for k,v in d.items():
                op=min if k.startswith('min_') else max
                aggregate[k]=op(aggregate.get(k,v),v)
            if (j+1)%16==0:
                print('complete blocks',j+1,'through',str(j).zfill(3),'seconds',round(time.perf_counter()-start,1),flush=True)
    print(json.dumps(aggregate,sort_keys=True,indent=2))
    print('all original lower integer SHA, sums, means, second moments, maxima, cap hits match',256*65536)
    print('elapsed seconds',round(time.perf_counter()-start,2),'summed block CPU seconds',round(seconds,2))
