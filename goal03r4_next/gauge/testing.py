"""Frozen, restartable product-test reductions. Replays never add samples."""
from nodes import *
import time,tempfile,hashlib,json
from datetime import datetime
def stamp():return datetime.now().astimezone().isoformat(timespec='seconds')
def reduce(x,R,lower):
    # Approximate real rows, including truncation. Log always rounded down.
    assert np.isfinite(x).all() and np.min(x)>=-1.e-9
    y=np.maximum(0.,x-1.e-8) if lower else np.minimum(x+1.e-8,R)
    alpha=1. if lower else .999/R
    z=np.log1p((alpha if lower else -alpha)*y)
    v=np.floor((z-1.e-14)*2**44).astype('<i8')
    assert np.max(np.abs(v))*float(len(v))<9.e18
    return v
def run(label,block,count,mode,worker,parts):
    loc=here/(label+'.jsonl')
    tmp=Path(tempfile.gettempdir())/'tirg_gauge_frozen'/label
    if mode=='formal':tmp.mkdir(parents=True,exist_ok=True)
    assert mode in ('formal','cold','check')
    ref=[json.loads(line) for line in loc.read_text().splitlines()] if loc.exists() else []
    if mode!='formal':assert len(ref)==count
    if mode=='check':return ref
    tic=time.perf_counter()
    out=[]
    completed=0
    print('start',stamp(),label,mode,count,flush=True)
    for j in range(count):
        path=tmp/('%05d.json'%j)
        if mode=='formal' and path.is_file():a=json.loads(path.read_text())
        else:
            t=time.perf_counter();u=time.process_time()
            a=block(j,worker)
            a.update(cpu=time.process_time()-u,wall=time.perf_counter()-t,end=stamp())
            if mode=='formal':
                q=path.with_suffix('.part')
                q.write_text(json.dumps(a),encoding='ascii')
                q.replace(path)
            completed+=1
        assert a['j']==j
        if ref:
            for k in ['j','sha256','total']:assert a[k]==ref[j][k],(k,j)
        out.append(a)
        if j%parts==0 or j+1==count:
            print(stamp(),label,j,a['total'],a['sha256'][:18],round(time.perf_counter()-tic,3),flush=True)
    if not ref:
        assert mode=='formal'
        with loc.open('xb') as f:
            for a in out:f.write((json.dumps(a,separators=(',',':'))+'\n').encode())
    print(label,mode,'computed',completed,'aggregate',sum(v['total'] for v in out),flush=True)
    return out
