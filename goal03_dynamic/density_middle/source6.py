"""Integer stream for the remaining sixth, seventh and eighth Wick ranks."""
from pathlib import Path
import sys,gzip,struct,json,hashlib
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_top'))
import expand as a
c=a.qk
F=a.F
S=10**18
record=struct.Struct('<8s16s')
from functools import cache
@cache
def archive():return c.assemble_input()[1]
def source(n):
    if n==6:
        with gzip.open(here.parent/'density_six'/'words6.json.gz','rt',encoding='ascii')as fp:
            for seen,k,l,r in json.load(fp):
                if seen:continue
                H=bytes.fromhex(k)
                yield H,F(l)*a.P//1,-((-F(r)*a.P)//1)
    else:
        old=archive()
        for H,l,r in a.stream(n):
            if H not in old:yield H,l,r
def make(work):
    meta=[]
    for n in (6,7,8):
        mult=10**6*S*500
        limit=0
        count=0
        sha=hashlib.sha256()
        with (work/f'source{n}').open('xb')as fp:
            for H,l,r in source(n):
                assert len(H)==n and l*r>0 and l<=r
                rate=c.rate(H)
                x=l*mult//(rate*a.P)
                assert (x+2)*rate*a.P>=r*mult
                limit=max(limit,abs(x))
                z=record.pack(H,x.to_bytes(16,'little',signed=True))
                fp.write(z)
                sha.update(z)
                count+=1
        assert count=={6:79284,7:133944,8:1840026}[n]
        meta.append(dict(n=n,count=count,max_abs=limit,sha256=sha.hexdigest()))
        print(meta[-1],file=sys.stderr,flush=True)
    return meta
if __name__=='__main__':print(json.dumps(make(Path(sys.argv[1])),indent=1))
