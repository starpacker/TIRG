"""Price of the exploratory no-contact interpolant, conditional on input energies."""
from charge import *
from hashlib import sha256
from collections import Counter
import dual
def data():
    p=here.parent/'density_insert'/'energy.json'
    a=json.loads(p.read_bytes(),parse_float=F)
    E={(m,j,K):e for m,j,K,e in a['table']if 5<=m<=9}
    assert len(E)==sum(m>=5 for m,j,K,e in a['table'])
    assert all(abs(root(sum(e for (r,j,K),e in E.items() if r==m))-a['averaged'][m])<F(1,10**12)for m in range(5,10))
    return E,sha256(p.read_bytes()).hexdigest()
def run(old=None):
    E,digest=data()
    parts={m:marked({i:x for i,x in E.items()if i[0]==m})for m in range(5,10)}
    negative=Counter()
    for z in parts.values():negative.update(z)
    T=Counter({i:F(v)for i,v in enumerate(['1.1815','.623','2.943','1.571','1.393'],6)})
    out=dict(energy_sha256=digest,bins=len(E),by_m={str(m):[ceil6(t)for t in row.values()]for m,row in parts.items()},
             negative=[ceil6(negative[i])for i in range(1,13)])
    for a,row in [('marked',negative),('old',T),('joint',negative+T)]:
        out[a]=dual.price(row,old[a]['params']if old else None)
    return out
if __name__=='__main__':
    path=here/'insert.json'
    if '--store'in sys.argv:
        x=run()
        with path.open('x',encoding='ascii')as f:json.dump(x,f,indent=1);f.write('\n')
    else:
        saved=json.loads(path.read_bytes())
        x=run(saved)
        assert x==saved
    print(x['negative'])
    print({tag:x[tag]['total']for tag in ('marked','old','joint')})
