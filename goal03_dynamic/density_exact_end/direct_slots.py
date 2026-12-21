"""Cartesian labelled pairings against the compiled derivative-slot Gram."""
from overlap import *
import struct,collections
sys.path.insert(0,str(here8.parent/'density_signed_check'))
import direct as d
def mult(H,x):
    return 1+d.mag(d.V[x])*3-H.count(x)
def expand_all(n,r):
    z=collections.defaultdict(list)
    for H,w in d.inputs(n-r+1).items():
        for x,b in collections.Counter(H).items():
            P=H.replace(bytes([x]),b'',1)
            for A,v in d.terms(x,r):
                z[bytes(sorted(P+A))].append((A,w*b*v*mult(H,x)))
    return z
def check():
    with tempfile.TemporaryDirectory(prefix='tirg-compare-')as tmp,compiled()as api:
        path=Path(tmp)/'vector'
        with path.open('xb')as out:
            for n in [7,8]:
                cnt=0
                for H,w in d.inputs(n).items():
                    R=d.orbit(H)
                    if H!=min(R):continue
                    tag=n<<56
                    for i,x in enumerate(H):tag+=x<<(7*(n-1-i))
                    v=[w*len(R)*mult(H,x)/d.S for x in H]+[0.]*(8-n)
                    out.write(struct.pack('<Q10d',tag,0.,*[-a for a in v],0.))
                    cnt+=1
                assert cnt==4
        b=np.zeros((4,4))
        for f in range(3,8):
            b+=np.array(cost(api,path,4,4,f)['values'])[:,0].sum(axis=0)
    exact={}
    def compare(j,n,r,s,X,Y):
        z=d.evaluate(n,r,s,X,Y)
        y=b[j,:1+min(r,s)]
        np.testing.assert_allclose(y,z['decimal'],rtol=1e-11,atol=1e-19)
        assert (b[j,len(y):]==0).all()
        exact[f'{n}_{r}_{s}']=dict(products=z['products'],exact=z['by_shared'],gram=y.tolist(),
                                max_abs=float(np.max(abs(y-z['decimal']))))
    X=expand_all(10,3);compare(0,10,3,3,X,X)
    del X
    X=expand_all(9,3);Y=expand_all(9,2)
    compare(1,9,3,3,X,X);compare(2,9,3,2,X,Y);compare(3,9,2,2,Y,Y)
    return exact
if __name__=='__main__':print(json.dumps(check(),indent=1))
