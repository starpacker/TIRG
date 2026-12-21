"""Reprice both frozen stationary certificates on the archived Gaussian columns.

A third monotonicity bound controls the whole cubic damping at large amplitude.
Use --build only for the first write of each local receipt. Otherwise compare.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys,json,hashlib,tempfile
from types import FunctionType
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[1]
cold=root/'goal03r3/cold'
sys.path.insert(0,str(cold))
import guard as q
assert __debug__ and q.here==cold
def patch(quarter):
    src=(cold/'outward.c').read_text('utf8')
    changes=[
      ('bs,f[2]','bs,f[3]'),
      ('return a;\n}\n/* Upper', '''/* rho=s^2/d^2. .66871 + (1-.66871*2.974)*rho.
       Use .6687, and discard positive quadratic damping on the far tail. */
    a.f[2]=far?0:L(L(.6687)-mul(U(.989),r));
    if(a.f[2]<0)abort();
    return a;
}
/* Upper'''),
      ('out[2]','out[3]'),('val[2]','val[3]'),('v[2];','v[3];'),
      ('for(int i=0;i<2;i++){','for(int i=0;i<3;i++){'),
      ('L(i?.025:.005)','L(i==2?.0416666:(i?.025:.005))'),
      ('min2(val[0],val[1])','min2(val[2],min2(val[0],val[1]))'),
      ('min2(v[0],v[1])','min2(v[2],min2(v[0],v[1]))'),
      ('double corners[2]={0,0};','double corners[3]={0,0,0};'),
      ('for(int j=0;j<2;j++)corners','for(int j=0;j<3;j++)corners'),
      ('min2(corners[0],corners[1])','min2(corners[2],min2(corners[0],corners[1]))')]
    if quarter:
        changes.extend([('U(.00585856)','U(.00146464)'),('pos,sq(sq(sq(X)))','pos,mul(.25,sq(sq(sq(X))))')])
    for a,b in changes:
        assert src.count(a)==1,(a,src.count(a))
        src=src.replace(a,b)
    return src
def compute(quarter):
    src=patch(quarter)
    base=json.loads((cold/'complete.json').read_bytes())['outputs']
    def read(f):
        path=root/'goal03r22'/f
        assert hashlib.sha256(path.read_bytes()).hexdigest()==base[f]
        return np.load(path)
    X=read('static.npy')
    S=np.column_stack([read('sharp.npy'),read('high.npy')])
    assert X.shape==(q.N,29) and S.shape==(q.N,4)
    data=q.fields(X,S)
    work=Path(tempfile.mkdtemp(prefix='tirg_joint_'))
    print('C source',work,hashlib.sha256(src.encode()).hexdigest(),flush=True)
    (work/'outward.c').write_bytes(src.encode())
    g=q.compile_guard
    compile_guard=FunctionType(g.__code__,dict(g.__globals__,here=work))
    solve=compile_guard(work)
    centers=q.at(data,0)
    def cap(block):
        y=solve(block,False,7,2.)
        idx=y>.01
        if idx.any():y[idx]=np.minimum(y[idx],solve(block[idx],False,12,2.))
        return y
    with ThreadPoolExecutor(5) as pool:
        prices=np.concatenate(list(pool.map(cap,np.array_split(centers,352))))
        print('cap',prices.mean(),prices.max(),flush=True)
        order=[49]+list(range(1,49))
        ranks=np.stack(list(pool.map(lambda j:q.rank(data,j,solve,1500,9),order)))
    return prices,ranks[np.argsort(order)]
def run(quarter):
    path=here/('quarter.npz' if quarter else 'whole.npz')
    if '--build' in sys.argv:assert not path.exists()
    x,y=compute(quarter)
    if '--build' in sys.argv:
        with path.open('xb') as f:np.savez_compressed(f,cap=x,rank=y)
    with np.load(path) as data:
        assert np.array_equal(x,data['cap']) and np.array_equal(y,data['rank'])
    print('Verified',path.name,flush=True)
if __name__=='__main__':
    if '--patch' in sys.argv:
        print(patch(True))
    else:
        for quarter in (True,False):run(quarter)
