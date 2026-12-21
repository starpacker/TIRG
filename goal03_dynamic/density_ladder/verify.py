"""Read-only certificate check. --full includes all low-rank projections."""
import sys,gzip,json
from fractions import Fraction as F
from collections import Counter,defaultdict
import obstruction,products,reverse,collapse,cross,fisher,drift
from standalone import Transfer
assert __debug__
def read(n):return obstruction.read('density_ladder/'+n)
def cross_lower():
    g=read('collapsed')
    X=Counter();Y=Counter()
    for n in [7,8]:
        src=obstruction.here.parent/'density_drop'/f'from{n}.json.gz'
        for v,l,r in json.loads(gzip.decompress(src.read_bytes())):
            if len(v)//2<=4:
                X[v]+=F(l)*10**6;Y[v]+=F(r)*10**6
    assert set(X)=={v for v,l,r in g['words']}and len(X)==834
    for v,l,r in g['words']:
        assert F(l,g['grid'])<=Y[v] and F(r,g['grid'])>=X[v]
def full():
    test=Transfer(10**42,6)
    def put(H,n,s):
        assert s==test.scale
        test.push(H,n)
    def rev(d,table):
        assert reverse.check(d,table)==read('reverse')[str(d)]
    p,v=collapse.work(rev)
    assert p==read('products') and v==read('collapsed')
    print('Signed transfer and reverse checks passed.',flush=True)
    G=defaultdict(Counter)
    assert fisher.run(G,put)==read('fisher')
    assert fisher.encode(G)==read('bins')
    assert test.price()==read('standalone_check')['full']
    print('All true-generator columns and transfers passed.',flush=True)
if __name__=='__main__':
    assert obstruction.run()==read('obstruction')
    cross_lower()
    cross.check_force()
    assert cross.check_words()==read('standalone_check')['test']
    rows=defaultdict(Counter)
    for i,j,k,x in read('bins'):rows[i,j][tuple(k)]=obstruction.F(x)
    assert drift.trial(rows)==read('drift')
    if '--full'in sys.argv:full()
    print('Three full contractions only:',read('drift')['physical'])
