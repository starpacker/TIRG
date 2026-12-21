"""Standalone check of the 1..4 pilot outputs, independent of all scratch caches."""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
from math import prod, factorial
from hashlib import sha256
import json
import numpy as np
import argparse
here=Path(__file__).resolve().parent
def read(p):return json.loads((here/p).read_bytes())
roots=dict(a=(1,0,0),c=(1,2,0),d=(-1,-1,0))
def radial(x):return sum(a*a for a in x)
modes=[k for k in product(range(-3,4),repeat=3)if radial(k)<=9]
qt=[2.974+9*radial(k)for k in modes]
def group(root):
    for perm in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            def act(k):return tuple(k[p]*s for p,s in zip(perm,signs))
            if act(root)==root:yield [modes.index(act(k))for k in modes]
def metric(tag,root,images):
    n=tag>>56;v=tag%(1<<56)
    assert 1<=n<=4 and 0<=v<128**n
    w=tuple((v>>(7*j))%128 for j in reversed(range(n)))
    assert all(sum(row)==0 for row in zip(root,*(modes[k]for k in w)))
    orbit={tuple(sorted(image[k]for k in w))for image in images}
    assert min(orbit)==w
    nu=prod(factorial(m)for m in Counter(w).values())/prod(qt[k]for k in w)
    return nu/len(orbit),sum(qt[k]for k in w)
def raw_data(dest,s):
    p=dest/(s+'actual')
    before=read('../density_insert/actual_'+s+'.json')
    assert before['sha256']==sha256(p.read_bytes()).hexdigest()
    w=np.fromfile(p,dtype='<u8,<f8')
    w=w[(w['f0']>>56)<=4]
    return w[np.argsort(w['f0'])]
def check(dest=None,store=False):
    before=read('signed.json')
    original=read('direct.json')
    total=0;error=0.;interp=0.
    file=here/'before.npz'
    if store:
        with file.open('xb')as g:np.savez_compressed(g,**{s:raw_data(dest,s)for s in roots})
    with np.load(file,allow_pickle=False)as data:
        for s,root in roots.items():
            images=list(group(root))
            a=data[s]
            if dest:np.testing.assert_array_equal(a,raw_data(dest,s))
            b=np.fromfile(here/(s+'contact'),dtype='<u8,<f8,<f8')
            b=b[np.argsort(b['f0'])]
            c=np.fromfile(here/(s+'old'),dtype='<u8,<f8,<f8')
            tags=c['f0']
            assert np.all(tags[1:]>tags[:-1]) and np.array_equal(tags,a['f0']) and np.array_equal(tags,b['f0'])
            var,lam=np.array([metric(int(k),root,images)for k in tags]).T
            def norm(x):return float(np.linalg.norm(x[mask]*np.sqrt(var[mask])))
            for k in range(1,5):
                mask=tags>>56==k
                total+=int(mask.sum())
                x=a['f1'];y=b['f2'];z=b['f1'];d=c['f1'];e=c['f2']
                old=original[s][str(k)]
                ref=before[s]['summary'][str(k)]
                assert old['words']==int(mask.sum())==ref['n']==ref['nc']
                def test(obs,v):np.testing.assert_allclose(obs,v,rtol=2e-9,atol=2e-13)
                test(norm(x),ref['original9'])
                test(norm(y),ref['contact9'])
                test(norm(z),ref['contact18'])
                test(norm(x+y),ref['total9'])
                test(norm(y-z),ref['delta'])
                test(norm(d),old['true_lambda'])
                test(norm(e),old['pilot9'])
                test(norm(d-e),old['interpolation'])
                test(norm(x-e),old['uncorrected_difference'])
                test(norm(x+y-e),old['corrected_difference'])
                error=max(error,norm(x+y-e));interp=max(interp,norm(d-e))
                block=read('block.json')['summary'][s]['by_degree'][k]
                for val,est in zip((z,z/np.sqrt(lam),z*np.sqrt(lam)),block[3:6]):
                    assert norm(val)<=est
    assert total==20362 and error<1e-11
    print(dict(orbits=total,same_grid=error,interpolation=interp))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--actual',type=Path)
    parser.add_argument('--store',action='store_true')
    options=parser.parse_args()
    if options.store and not options.actual:parser.error('need source for --store')
    check(options.actual,options.store)
