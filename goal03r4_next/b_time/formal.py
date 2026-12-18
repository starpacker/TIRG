"""One fixed test for the same-site and nearest reverse leg sum."""
from fiber import *
import json
seed=70196595236539141603047
blocks,size,width=128,16384,128
def prepare():
    global tmp,op
    tmp,op=b.force.prepare()
def worker(i):
    start=time.perf_counter()
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,i])))
    pack=[]
    for j in range(size//width):
        t,v,m,data=run(rng,op,width)
        bound,raw=scales(data)
        tile=np.column_stack((t,v,m,bound,raw))
        assert np.isfinite(tile).all()
        pack.append(tile)
    t,v,m,bound,raw=np.concatenate(pack).T
    def guard(x):return x+2e-9+abs(x)*1e-7
    tail=guard(bound)>limit
    coin=m<2.e-9
    x=np.minimum(1.2,guard(t))+np.minimum(limit,guard(np.where(tail,raw,v)))
    x[coin]=5.2
    z=np.log1p(-.18*x)
    assert np.max(abs(z))<10
    y=np.floor((z-2.e-12)*2**43).astype(np.int64)
    row=dict(i=i,size=size,sha=hashlib.sha256(y.tobytes()).hexdigest(),total=int(y.sum()),
             min_gate=float(m.min()),coins=int(coin.sum()),fallback=int(tail.sum()),
             empirical_primary=float(t.mean()),empirical_lag=float(v.mean()),
             test_mean=float(x.mean()),test_ms=float(x@x/size),mx=float(x.max()),
             lo=float(x.min()),raw=float(raw.max()),gate_bound=float(bound.max()))
    return row,time.perf_counter()-start
if __name__=='__main__':
    assert __debug__
    from concurrent.futures import ProcessPoolExecutor
    mode=sys.argv[1]
    assert mode in ('formal','replay')
    sink=here/'formal.jsonl'
    data=[] if not sink.exists() else [json.loads(r) for r in sink.read_text(encoding='ascii').splitlines()]
    assert len(data)<=blocks and [x['i'] for x in data]==list(range(len(data)))
    replay=mode=='replay'
    if replay:assert len(data)==blocks
    start=time.perf_counter()
    ids=range(0 if replay else len(data),blocks)
    with ProcessPoolExecutor(max_workers=4,initializer=prepare) as pool:
        for i,(row,sec) in zip(ids,pool.map(worker,ids)):
            assert i==row['i']
            if replay:assert row==data[i]
            else:
                with sink.open('a',encoding='ascii',newline='\n') as f:f.write(json.dumps(row,separators=(',',':'))+'\n')
            print(mode,i,sec,time.perf_counter()-start,row['sha'],flush=True)
    print('wall',time.perf_counter()-start,flush=True)
