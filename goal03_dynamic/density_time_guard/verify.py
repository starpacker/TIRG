"""Rational time margins and a separately implemented comparison of the vertex magnitudes."""
from rational import *
import numpy as np,sys
from window import operators as original
from mass import measure
assert __debug__
def readfile(x):return json.loads((root0/(x+'.json')).read_bytes())
def branches():
    W=z.weights()
    assert len(W)==60 and sum(abs(v) for v in W.values())==F(475,12)
    counts=Counter();names=set();direct=set()
    for t in W:
        for p in range(max(t)):
            E=tuple(sorted((b,l)for b,l in zip(z.legs,t)if l<=p))
            for A,V,k,y,j in schedule(t,p,E):
                names.add(tag0(A,k,y,j))
                counts[len(A)]+=1
                assert E==tuple(sorted(A+V))
                assert 0<=k<=3 and (y is None or max(l for b,l in A)>y)
            for i,(b,r) in enumerate(E):
                for y in range(r,p+1):
                    for d in range(y,p+1):
                        rest=tuple((a,max(u-y,0))for j,(a,u) in enumerate(E)if u<=d and j!=i)
                        if len(rest)>=2:continue
                        for k in ({d-y}if d==y or any(u for a,u in rest)else {d-y,d-y-1}):
                            direct.add(f.shape_name(b,rest,k))
    assert direct==names and len(names)==39
    print('tags',len(names),dict(counts))
def verify():
    data=readfile('vertex')
    hs,L=operators()
    assert {str(k):str(v)for k,v in hs.items()}==data['coeff']
    assert L==data['matrix'] and scale==data['scale']
    h0,L0=operators(True)
    assert readfile('absolute')==dict(scale=scale,coeff={str(k):str(v)for k,v in h0.items()},matrix=L0)
    assert all(h0[k]>=v for k,v in hs.items())
    if '--cache'in sys.argv:
        from inputs import runall
        assert readfile('inputs')==runall()
    # Compare against a raw ordered tensor over the physical Fock array,
    # generated via every contraction position (different kernel code).
    if '--algebra'in sys.argv:
        a=original();w=np.array(L)/scale
        assert np.min(w-a)>-2e-11 and np.max(w-a)<3e-10
        print('operator',np.min(w-a),np.max(w-a))
    if '--mass'in sys.argv:
        b=readfile('mass')
        for k,v in measure().items():np.testing.assert_allclose(v,b[k],rtol=1e-11)
    branches()
    a=run()
    assert a==readfile('rational')and F(a['bound'])<F('.188')
    print('guard',a['bound'])
if __name__=='__main__':verify()
