"""Direct all-column checks with three cubic-invariant coherent tests, no output words."""
from lagaction import *
from functools import lru_cache
from itertools import combinations
import math
shell=[(i-1487)//4500 for i in q]
masks=[(),(0,2,3,8),(1,2,4,6,9)]
bits=[sum((x in m)<<j for j,m in enumerate(masks))for x in shell]
def parity(h):
    z=0
    for i in h:z^=bits[i]
    return z
def calculate(src):
    sys.path.insert(0,str(here.parent/'density_phase_current'))
    from graph import c
    assert list(c.q)==q
    # Use the actual rational drift, with the old common denominator.
    @lru_cache(maxsize=None)
    def part(a,k,C):
        z=Counter()
        for h,coef in c.vertex(a,C,k):z[parity(h)]+=coef
        return tuple(z.items())
    u=[Counter()for i in range(11)]
    for h,t in src.items():
        n=len(h)
        sign=parity(h)
        u[n][sign]-=c.rate(h)*(c.B//500)*t
        for a,na in Counter(h).items():
            rem=h.replace(bytes([a]),b'',1)
            for b0 in range(4):
                for sub,nb in Counter(combinations(rem,b0)).items():
                    sub=bytes(sub)
                    code=sign^bits[a]^parity(sub)
                    for k in range(4-b0):
                        for g,x in part(a,k,sub):u[n-1-b0+k][g^code]+=x*t*na*nb
        if c.vertex.cache_info().currsize>70000:c.vertex.cache_clear()
    return [[sum(x*(-1 if (1<<j)&g else 1)for g,x in r.items())for j in range(len(masks))]for r in u],c.B*Y
if __name__=='__main__':
    p=Path(sys.argv[1])
    trial={bytes.fromhex(h):v for h,v in json.loads((p/'trial.json').read_bytes()).items()}
    raw,den=calculate(trial)
    path=p/'coherent.json'
    obj=dict(sign_masks=masks,numerators=raw,denominator=den)
    if path.is_file():assert json.loads(path.read_bytes())==json.loads(json.dumps(obj))
    else:
        with path.open('x')as f:json.dump(obj,f,indent=1);f.write('\n')
    print([[round(x/den,5)for x in z]for z in raw])
