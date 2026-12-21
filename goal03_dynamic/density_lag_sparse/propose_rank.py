"""Select trial directions. The proposal carries no bound."""
from pathlib import Path
import sys,numpy as np, json,gzip,hashlib
from math import prod,factorial,sqrt
from collections import Counter
from itertools import product,permutations
here=Path(__file__).resolve().parent
points=[v for v in product(range(-3,4),repeat=3)if sum(x*x for x in v)<=9]
q=[1487+4500*sum(x*x for x in v)for v in points]
codes=[x+64*y+4096*z for x,y,z in points]
transforms=[bytes(points.index(tuple(i*h[j]for i,j in zip(s,p)))for h in points)for s in product((-1,1),repeat=3)for p in permutations(range(3))]
def read(key):
    f=here.parent/(key+'.json')
    if f.is_file():return json.loads(f.read_bytes())
    return json.loads(gzip.decompress((here.parent/(key+'.json.gz')).read_bytes()))
def mult(h):return prod(factorial(v)for v in Counter(h).values())
def weight(h,n):return sqrt(mult(h)/n*prod(500/q[j]for j in h))
def orbit(h):return {bytes(sorted(transforms[i][j]for j in h))for i in range(48)}
def select(src,n,count):
    dtype=np.dtype('V8,i4,i4,7f8')
    data=[]
    total=0.
    gin=read('density_phase_lag/grids')['stats'][str(n)]
    with (src/f'rows{n}.bin').open('rb')as f:
        sha=hashlib.sha256()
        for b in iter(lambda:f.read(72*65536),b''):
            sha.update(b)
            v=np.frombuffer(b,dtype)
            a=v['f1']/500
            t=v['f3'][:,2]
            s=t*t*np.where(a>144,a/np.maximum(1.22335*a-144,1),0)
            total+=float(s.sum())
            ids=np.argpartition(s,-min(count,len(v)))[-count:]
            data.extend((float(s[j]),bytes(v[j][0])[:n],float(t[j]),float(a[j]),int(v[j][2]))for j in ids if s[j]>0)
            if len(data)>5*count:data=sorted(data,reverse=True)[:count]
    print(n,sha.hexdigest(),gin.keys(),flush=True)
    assert sha.hexdigest() in gin.values()
    trial={}
    for s,h,t,a,o in sorted(data,reverse=True)[:count]:
        assert abs(a-sum(q[k]for k in h)/500)<1e-12
        assert len(orbit(h))==o and min(orbit(h))==h
        trial[h.hex()]=round(1e8*t/(sqrt(a)*weight(h,o)))
    print(n,len(trial),max(map(abs,trial.values())),total,sum(x[0]for x in sorted(data,reverse=True)[:count]),flush=True)
    return trial
if __name__=='__main__':
    dest=Path(sys.argv[2])
    d={h:t for n,m in zip((7,8),sys.argv[3:5])for h,t in select(Path(sys.argv[1]),n,int(m)).items()}
    with (dest/'trial.json').open('x')as f:json.dump(d,f,indent=1);f.write('\n')
