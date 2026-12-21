"""Transport the frozen sixth-rank trial to its lower ranks and combine once."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from math import ceil,isqrt,prod
import gzip,struct,json,sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_drop_add'))
import six_to_low as s
q=s.q
grid=10**28
def fixed(n):
    st=str(abs(n)).zfill(29)
    return ('-'if n<0 else '')+st[:-28]+'.'+st[-28:]
def up(x):return fixed(ceil(x*grid))
def lower(x):return fixed(x*grid//1)
def root(a):return up(F(isqrt(a.numerator*grid**2//a.denominator)+1,grid))
def summarize(rows):
    ns=Counter()
    center=[F(),F()]
    for H,(l,r)in rows.items():
        a,b=F(l,grid),F(r,grid)
        assert a<=b
        w=F(q.mul(H)*500**len(H),q.orbit(H)*prod(q.q[i]for i in H))
        ns[len(H)]+=max(a*a,b*b)*w*500/q.rate(H)
        if len(H)<=4:
            v=q.S.final(q.dec(H),())*500/q.rate(H)
            center[0]+=min(v*a,v*b)
            center[1]+=max(v*a,v*b)
    return dict(size=len(rows),second_center=[lower(center[0]),up(center[1])],
                negative=root(sum(ns.values())),by_rank={m:root(v)for m,v in sorted(ns.items())})
def compute():
    with gzip.open(home.parent/'density_drop'/'rows.json.gz','rt',encoding='ascii')as f:
        raw={bytes.fromhex(H):(F(l)*10**6*grid//1,ceil(F(r)*10**6*grid))for H,l,r in json.load(f)}
    rec=struct.Struct('<6s2x16s')
    X={k:(int.from_bytes(x,'little',signed=True),)*2 for k,x in rec.iter_unpack(gzip.decompress((home/'trial.gz').read_bytes()))}
    assert len(X)==165966 and len(raw)==11456
    added=s.transfer(X,grid)
    result=raw.copy()
    for H,(u,v) in added.items():
        a,b=result.get(H,(0,0))
        result[H]=(a+u,b+v)
    out=[[H.hex(),x,y]for H,(x,y)in sorted(result.items())]
    path=home/'returned.json.gz'
    if '--store' in sys.argv:
        with path.open('xb')as f:f.write(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
    else:assert json.loads(gzip.decompress(path.read_bytes()))==out
    return dict(unit='1e-6',scale=grid,base=summarize(raw),trial=summarize(added),combined=summarize(result))
if __name__=='__main__':print(json.dumps(compute(),indent=1))
