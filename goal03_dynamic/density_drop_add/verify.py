"""Compare with individual ordered generator slots, including signed input intervals."""
from six_to_low import transfer,q,d,units
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
import gzip,json
def direct(H):
    out=Counter()
    for i,k in enumerate(H):
        W=H[:i]+H[i+1:]
        for b in range(4):
            for pos in combinations(range(5),b):
                C=bytes(W[j]for j in pos)
                Y=bytes(x for j,x in enumerate(W) if j not in pos)
                for r in range(1+min(3-b,b)):
                    for U,v in q.vertex(k,C,r):
                        out[q.canon(Y+U)]+=v
    return {h:F(v*500,q.B*q.rate(H))for h,v in out.items() if v}
def run():
    with gzip.open(d.base.parent/'density_six'/'words6.json.gz','rt') as fp:
        rows=json.load(fp)
    keys=[bytes.fromhex(h)for yes,h,x,y in rows if yes]
    keys.extend(bytes.fromhex(h)for _,h,_,_ in rows[::851])
    keys.extend([bytes([61])*6,q.canon(bytes([0,122,0,122,2,120]))])
    keys=sorted(set(keys))
    direct_data={H:direct(H)for H in keys}
    tests=[]
    for scale in (10**18,10**24):
        lo=Counter()
        hi=Counter()
        data={}
        for i,H in enumerate(keys):
            a=(-1)**i*(units+i)
            b=a+2*i+1 if i%3 else a
            data[H]=a,b
            for h,w in direct_data[H].items():
                lo[h]+=min(a*w,b*w)*scale/units
                hi[h]+=max(a*w,b*w)*scale/units
        actual=transfer(data,scale)
        for h in set(lo)|set(actual):
            a,b=actual.get(h,(0,0))
            assert a<=lo[h]<=hi[h]<=b
        tests.append(dict(scale=scale,outputs=len(actual),all_enclosed=True))
    assert transfer({})=={}
    return dict(inputs=len(keys),tests=tests)
if __name__=='__main__':print(json.dumps(run(),indent=1))
