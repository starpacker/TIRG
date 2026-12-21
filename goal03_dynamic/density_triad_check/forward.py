"""Forward lift to check the full reverse high-rank contractions at 10^-50."""
import sys,json,gzip,tempfile,os
from pathlib import Path
from collections import Counter
from math import prod
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_patch_exact'))
import exact_lift as h
D=10**50
assert __debug__ and h.scale==150000*10**28
def solve(trial):
    counts=Counter()
    active=Counter()
    directions=Counter()
    sq=Counter()
    with tempfile.TemporaryDirectory(prefix='tirg-triad-forward-') as tmp:
        api=h.compile_lift(Path(tmp))
        try:
            for data in h.run_api(api,trial):
                for word,n,val,prior,updates,o,hit in h.row.iter_unpack(data):
                    key=word[:n]
                    counts[n]+=1
                    directions[n]+=o
                    x=int.from_bytes(val,'little',signed=True)
                    assert x*72000%(150000*o)==0
                    if not x:continue
                    active[n]+=1
                    a=x*x*h.c.mul(key)*500**(n+1)*D
                    b=o*h.scale**2*prod(h.c.q[i]for i in key)*h.c.rate(key)
                    sq[n]+=-((-a)//b)
        finally:
            api.done()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    return [[n,counts[n],directions[n],active[n],sq[n]]for n in (6,7)]
def run():
    table={}
    for label in ('combined','curvature'):
        trial={bytes.fromhex(key):x for key,x in json.loads(gzip.decompress((here.parent/'density_triad'/(label+'.gz')).read_bytes()))}
        assert len(trial)==11592
        table[label]=solve(trial)
        print(label,table[label],flush=True)
    return dict(scale=D,entries=table)
def compare(result):
    checked=json.loads((here.parent/'density_triad/high.json').read_bytes())
    assert checked['scale']==result['scale']
    for j,item in enumerate(checked['results']):
        for i,tag in enumerate(('curvature','combined')):
            assert result['entries'][tag][j]==[item['n'],*item['counts'][:2],item['counts'][2+i],item['square'][i]]
if __name__=='__main__':
    path=here/'forward.json'
    a=run() if '--compare' not in sys.argv else json.loads(path.read_bytes())
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(a,f,indent=1);f.write('\n')
    else:assert json.loads(path.read_bytes())==a
    compare(a)
    print('All high-row quadratic sums agree.')
