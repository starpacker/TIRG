"""Frozen two tests of functions of ONE equilibrium field. No proposed state, gate flag or movie."""
from pathlib import Path
import hashlib, json, sys, argparse, time, zlib
from pilot import Gate,Q,W,np
HERE=Path(__file__).resolve().parent
TAG=240195686412255794256849397614629784715
BATCH=(8192,65536)
BLOCKS=(128,512)
TAU=.175
GRID=np.r_[.1729,.173+.003*1.035**np.arange(298),90.]
assert GRID[-2]<GRID[-1] and all(np.diff(GRID)>0)
CORE=('static_test.py','pilot.py','space.py','price.c','rare.h','space.h','test.h','conditions.h','FREEZE.md')
def sha(v):return hashlib.sha256(v).hexdigest()
def code():
    return {name:sha((HERE/name).read_bytes().replace(b'\r\n',b'\n')) for name in CORE}
def payout(g,x,marked):
    d,j=g.run(x,kappa=4.,grid=GRID,high=marked)
    i=j.max(1)
    err=(j<0).any(1)
    wt=np.minimum(1.717,d[:,0]*(1.+1.e-8)+1.e-14)
    y=wt*np.maximum(GRID[i]+.00205-TAU,0.)**2
    y=np.where(err,8.,np.minimum(8.,y+1.e-11))
    return y,err
def simulate(g,s,b):
    N=BATCH[s]
    rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence([TAG,s,b])))
    x=rng.standard_normal((N,123))/np.sqrt(Q+.6)
    norm=np.einsum('ij,ij->i',x,x)
    meta=dict(test=s,block=b,N=N)
    if s==0:
        y,err=payout(g,x,False)
        # Ideal domain includes the condition ||x||^2 <= 12.99.
        outside=norm>12.99001
        y=np.where(outside,0.,y)
        a=np.minimum(1<<40,np.ceil((y/8.+1.e-12)*(1<<40))).astype('<u8')
        meta.update(outside=int(outside.sum()),undecided=int((err&~outside).sum()),
                    saturated=int(np.sum(a==(1<<40))),total=int(a.sum()))
        raw=a.tobytes()
    else:
        mark=9.5*rng.random(N)
        f=g.cut(x,mark)
        a=np.where(f<-.5,np.where(f<-1.5,1,0),3).astype(np.uint8)
        sel=np.flatnonzero((a==3)&(norm<12.98999))
        if len(sel):
            y,err=payout(g,x[sel],True)
            a[sel[(~err)&(y<7.999999)]]=2
        # 0,1 certified by cheap screens. 2 certified by positive matrix.
        # 3 possibly in marked tail. Every such row is charged in full.
        hist=np.bincount(a,minlength=4)
        meta.update(hist=hist.tolist(),uncertain=np.flatnonzero(a==3).tolist())
        raw=(a[::4]+(a[1::4]<<2)+(a[2::4]<<4)+(a[3::4]<<6)).tobytes()
    meta['sha']=sha(raw)
    return meta,raw
def check(g,s,b):
    meta,raw=simulate(g,s,b)
    lines=(HERE/f'static{s}.jsonl').read_bytes().splitlines()
    assert json.loads(lines[b])==meta
    return meta
def compute(g,s,work):
    work.mkdir(parents=True,exist_ok=True)
    t=time.perf_counter()
    for i in range(BLOCKS[s]):
        file=work/f'{s}_{i:04}.bin'
        if file.is_file():
            rec,blob=file.read_bytes().split(b'\n',1)
            assert sha(zlib.decompress(blob))==json.loads(rec)['sha']
            continue
        meta,raw=simulate(g,s,i)
        data=json.dumps(meta,separators=(',',':')).encode()+b'\n'+zlib.compress(raw,6)
        tmp=file.with_suffix('.tmp')
        tmp.write_bytes(data)
        tmp.replace(file)
        if i==0 or (i+1)%8==0 or meta.get('uncertain'):
            print(s,i,round(time.perf_counter()-t,2),meta,flush=True)
def collect(s,work):
    meta=bytearray();payload=bytearray()
    for i in range(BLOCKS[s]):
        rec,blob=(work/f'{s}_{i:04}.bin').read_bytes().split(b'\n',1)
        d=json.loads(rec)
        assert (s,i,BATCH[s])==(d['test'],d['block'],d['N'])
        assert sha(zlib.decompress(blob))==d['sha']
        meta+=rec+b'\n'
        payload+=len(blob).to_bytes(4,'little')+blob
    for path,obj in [('jsonl',meta),('zblocks',payload)]:
        p=HERE/f'static{s}.{path}'
        if p.is_file():
            assert obj==p.read_bytes()
        else:
            with p.open('xb') as out:out.write(obj)
if __name__=='__main__':
    assert __debug__
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['seal','compute','collect','check'])
    p.add_argument('--test',type=int,choices=[0,1])
    p.add_argument('--work',type=Path)
    p.add_argument('--threads',type=int,default=15)
    p.add_argument('--rows',type=int,nargs='+')
    args=p.parse_args()
    frozen=HERE/'locked.json'
    if args.mode=='seal':
        with frozen.open('x')as f:json.dump(code(),f,indent=1)
        sys.exit()
    assert json.loads(frozen.read_bytes())==code()
    tests=[0,1] if args.test is None else [args.test]
    if args.mode=='collect':
        for s in tests:collect(s,args.work)
        sys.exit()
    g=Gate(args.threads)
    try:
        for s in tests:
            if args.mode=='check':
                for b in args.rows or [0,BLOCKS[s]-1]:print(check(g,s,b))
            else:
                assert args.work is not None
                key=args.work/'locked.json'
                args.work.mkdir(parents=True,exist_ok=True)
                if not key.exists():key.write_bytes(frozen.read_bytes())
                assert json.loads(key.read_bytes())==code()
                compute(g,s,args.work)
    finally:g.close()
