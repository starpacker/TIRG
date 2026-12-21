"""Compute the unreflected 5 -> 8 pre-symmetrization norm using elementary momentum sums."""
import sys,os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations,product
from collections import Counter
from math import factorial,prod,isqrt,ceil
import json
import numpy as np
from hashlib import sha256
root=Path(__file__).resolve().parent
def read(path):return json.loads((root.parent/(path+'.json')).read_bytes(),parse_float=lambda x:F(float(x)))
vertices=[h for h in product(range(-3,4),repeat=3) if sum(t*t for t in h)<=9]
idx={h:i for i,h in enumerate(vertices)}
K=[sum(t*t for t in h)for h in vertices]
q=[1487+4500*v for v in K]
def group(v):
    for p in permutations(range(3)):
        for z in product((-1,1),repeat=3):
            def act(h):return tuple(s*h[j]for s,j in zip(z,p))
            if act(v)==v:yield [idx[act(h)]for h in vertices]
def weight(v,e):
    tri=Counter()
    for j,h in enumerate(vertices):
        for k,w in enumerate(vertices):
            u=tuple(x-y-z for x,y,z in zip(v,h,w))
            if u not in idx:continue
            t=idx[u];s=K[j]+K[k]+K[t]
            tri[s]+=F(500**3,36*q[j]*q[k]*q[t])
    return 336*sum(y*sum(z*500/(8*1487+4500*(n+k)) for k,z in tri.items())for n,y in e.items())
def check(art,v,s):
    path=art/(s+'actual')
    dig=sha256(path.read_bytes()).hexdigest()
    assert dig==read('density_insert/actual_'+s)['sha256']
    x=np.fromfile(path,dtype='<u8,<f8')
    assert len(np.unique(x['f0']))==len(x)
    with np.load(root.parent/'density_insert_contact/before.npz')as base:
        low=x[x['f0']>>56<=4]
        assert np.array_equal(low[np.argsort(low['f0'])],base[s])
    direct=np.fromfile(root.parent/'density_insert_contact'/(s+'old'),dtype='<u8,<f8,<f8')
    x=x[x['f0']>>56==5]
    tags=np.r_[direct['f0'],x['f0']]
    coeff=np.r_[direct['f1'],x['f1']]
    G=np.array(list(group(v)),dtype='u1')
    shell=np.array(K,'u1')
    norms=[]
    for m in range(1,6):
        sel=(tags>>56)==m
        t=tags[sel]
        H=np.array([(t>>(7*j))%128 for j in reversed(range(m))],dtype='u1').T.copy()
        assert (np.array(vertices)[H].sum(axis=1)==-np.array(v)).all()
        assert (H[:,1:]>=H[:,:-1]).all()
        stab=np.zeros(len(H),dtype=np.int32)
        for g in G:
            acts=np.sort(g[H],axis=1)
            stab+=np.all(acts==H,axis=1)
            assert np.all(np.sum((acts.astype(np.int64)-H)*128**np.arange(m-1,-1,-1),axis=1)>=0)
        assert (stab>0).all()and(len(G)%stab==0).all()
        mult=1;cnt=1
        for j in range(1,m):
            cnt=1+(H[:,j]==H[:,j-1])*cnt
            mult=mult*cnt
        # Aggregate integer squares by the sorted list of shells before forming rationals.
        z=Counter();dy=1<<190
        for f,l,h in zip(coeff[sel],(stab*mult).tolist(),np.sort(shell[H],axis=1)):
            u,b=float(f).as_integer_ratio()
            assert not dy%b
            z[h.tobytes()]+=l*(u*(dy//b))**2
        e=Counter()
        for h,a in z.items():e[sum(h)]+=F(500**m*a,48*dy**2*prod(1487+4500*k for k in h))
        norms.append(str(sum(e.values())))
    return dict(actual=dig,orbit=48//len(G),count=len(x),energy=norms,order8=str(weight(v,e)))
def run(art):
    return {k:check(art,v,k)for k,v in zip('acd',[(1,0,0),(1,2,0),(-1,-1,0)])}
def validate(data):
    z=sum(F(a['order8'])for a in data.values())
    old=read('density_mark_project/raw5')['5']
    assert abs(z-old['negative']['8']**2)<F('1e-12')
    assert abs(sum(F(a['energy'][-1])for a in data.values())-old['original']**2)<F('1e-10')
    print('rank8',float(z)**.5, 'rows',sum(d['count']for d in data.values()))
if __name__=='__main__':
    path=root/'eighth.json'
    if '--work'in sys.argv:
        data=run(Path(sys.argv[1+sys.argv.index('--work')]))
        validate(data)
        if '--write'in sys.argv:
            with path.open('x')as f:json.dump(data,f,indent=1);f.write('\n')
        assert data==json.loads(path.read_bytes())
    validate(json.loads(path.read_bytes()))
