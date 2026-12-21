"""Count all eligible words by a generating function, independent of the prefix tree."""
from pathlib import Path
import sys,gzip,json
from collections import Counter
from itertools import permutations,product
home=Path(__file__).resolve().parent
K=[v for v in product(range(-3,4),repeat=3)if sum(i*i for i in v)<=9]
degs=[sum(i*i for i in v)for v in K]
maps=[bytes.maketrans(bytes(range(123)),bytes(K.index(tuple(s[j]*v[p[j]]for j in range(3)))for v in K))
      for s in product((-1,1),repeat=3)for p in permutations(range(3))]
caps=[0]*7+[20,18,18,18,16,16]
def generate():
    table=[[Counter()for j in range(21)]for i in range(13)]
    table[0][0][0]=1
    for (x,y,z),a in zip(K,degs):
        p=x+64*y+4096*z
        for n in range(12):
            for h in range(21-a):
                row=table[n+1][h+a]
                for key,m in table[n][h].items():row[key+p]+=m
    return Counter({(i,h):table[i][h][0] for i in range(7,13)for h in range(14,caps[i]+1,2)})
def load(cam):
    return json.loads(gzip.decompress((home.parent/'density_hist_extend'/(cam+'.json.gz')).read_bytes()))
def validate():
    result=generate()
    count=Counter()
    s=set()
    for h,o,*t in load('A'):
        v=bytes.fromhex(h)
        orbit={bytes(sorted(v.translate(m)))for m in maps}
        assert len(orbit)==o and min(orbit)==v and v not in s
        assert not any(map(sum,zip(*(K[k]for k in v))))
        count[len(v),sum(degs[j]for j in v)]+=o
        s.add(v)
    assert dict(count)==dict(result)
    assert all(r[:2]==u[:2] for r,u in zip(load('A'),load('B'),strict=True))
    return dict(caps=caps[7:],orbits=len(s),words=sum(count.values()),counts=[[*a,t]for a,t in sorted(result.items())])
if __name__=='__main__':
    data=validate()
    path=home/'census.json'
    if path.exists():assert json.loads(path.read_bytes())==data
    print(json.dumps(data,indent=1))
