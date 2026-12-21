"""Direct old-source pairings with the compact pieces of the two Q controls."""
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_extra_freq'))
from project import raw1, r
from fractions import Fraction as F
from math import isqrt
import numpy as np
grid=10**24
def run(space):
    H,g,l,a,w=r.low()
    one=list(raw1())
    key={r.encoded(h).ljust(16,b'\0'):i for i,h in enumerate(H)if 1<=len(h)<=4}
    assert len(key)==847 and len(one)==len(H)
    check={v:(n,s)for v,n,s in r.read('density_reprice/cross')['histogram']if v*pow(1487,-1,4500)%4500<=4}
    ans=[0,0,0];err=[0,0,0]
    def data(i,v):
        lam=F(r.c.rate(H[i]),500)
        d=r.metric(lam)
        for j,y in enumerate((a[i],(2*(1-r.eta)*lam-2*r.b)*a[i]/d,one[i]/d)):
            x=F(v,10**18)*y
            q=isqrt((x*x*grid**2/w[i])//1)
            ans[j]+=q if x>0 else -q
            err[j]+=int(x!=0)
    for j in range(128):
        z=np.fromfile(space/f'd{j}',dtype='V16,V16,<u2')
        for k,word,n in z[z['f2']<=4]:
            i=key.pop(bytes(k))
            assert n==len(H[i])
            v=int.from_bytes(word,'little',signed=True)
            rate=r.c.rate(H[i])
            count,total=check[rate]
            check[rate]=count-1,total-v*v
            data(i,v)
    assert not key and set(check.values())=={(0,0)}
    s=r.read('density_union/join')
    assert abs(F(ans[0],grid)-F(s['center'][0],s['unit']))<=F(err[0],grid)+F(s['center'][1],s['unit'])
    return dict(grid=grid,centers=ans,widths=err,rows=847)
if __name__=='__main__':
    result=run(Path(sys.argv[1]))
    print(result)
    path=here/'compact.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert json.loads(path.read_bytes())==result
