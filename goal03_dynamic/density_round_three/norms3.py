"""A posteriori node norms from the small retained U1..U3 and D4 caches."""
from pathlib import Path
import sys
base3=Path(__file__).resolve().parent
sys.path.insert(0,str(base3.parent/'density_bern_three'))
from enclose import *
import lower
from hashlib import sha256
def norm(E,ids,V):
    n,lam,w=metrics(ids,z0(E))
    Q=np.zeros((10,V.shape[1]))
    Q[:6]=np.sqrt(np.stack([(w[n==r,None]*V[n==r]**2).sum(axis=0)for r in range(6)]))
    return Q
def fingerprint(x):
    t=sha256()
    for b in x:t.update(b.tobytes())
    return t.hexdigest()
def build(E):
    N=Time(18)
    P=np.load(tmp/(code(E)+'18.npz'))
    data={};hashes={};dims={}
    for j in [1,2,3]:
        ids,V=P[f'h{j}'],P[f'v{j}']
        hashes[str(j)]=fingerprint((ids,V))
        dims[str(j)]=len(ids)
        data[str(j)]=norm(E,ids,V)
    ids,W=lower.ll.merged(E)
    hashes['W']=fingerprint((ids,W))
    data['W']=norm(E,ids,W)
    data['4']=norm(E,ids,N.integrate(ids,W))
    for j,v in data.items():print(code(E),j,np.sqrt((v*v)@N.N.w),v.max(),flush=True)
    return dict(hash=hashes,dims=dims,norms={j:v.tolist()for j,v in data.items()})
if __name__=='__main__':
    values={code(E):build(E)for E in selected()}
    file=base3/'nodes.json'
    if '--store'in sys.argv:
        with file.open('x')as fp:json.dump(values,fp,separators=(',',':'));fp.write('\n')
    else:
        saved=read(file)
        for E,v in values.items():
            for k,x in v['norms'].items():np.testing.assert_allclose(saved[E]['norms'][k],x,rtol=1e-9)
