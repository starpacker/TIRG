"""Deterministic small alphabet comparison against fully ordered Wick derivatives."""
from pull import *
from check import pressure
def examine(api,E):
    j=idx[active(E)]
    S={j,122-j,61}
    # Include the whole stabilizer orbit of an orthogonal perturbation.
    for r in f.stab((active(E),)):
        h=int(sym[r,idx[(0,0,1)]])
        S|={h,122-h}
    def states(n):
        return [t for t in combinations_with_replacement(sorted(S),n) if z.total(tuple(f.ms[i]for i in t))==active(E)]
    I=states(4)+states(5)
    # C checks all reachable sources. Give zero coefficients to ones outside S.
    allwords=set(I)
    for n in (6,7):
        for H in states(n):
            for r in (range(2,4)if n==6 else (3,)):
                from itertools import combinations
                for take in combinations(range(n),r):
                    k=idx.get(z.total(tuple(f.ms[H[t]]for t in take)))
                    if k is not None:allwords.add(canon([k]+[i for j,i in enumerate(H)if j not in take]))
    direct=pressure(S)
    source={h:np.array([(-1)**(h[0]+h[-1]),1+sum(h)%7,(h[0]+h[1]-h[-1])*.03]) for h in I}
    a=sorted(allwords)
    wave=np.ascontiguousarray([source.get(h,np.zeros(3))*gcd4(h)for h in a])
    keys=np.full((len(a),6),255,np.uint8)
    for i,h in enumerate(a):keys[i,0]=len(h);keys[i,1:1+len(h)]=h
    v=f.ix.astype(np.int32)@np.array([1024,32,1],np.int32)
    identity=np.arange(123,dtype=np.uint8)
    g=np.ascontiguousarray(-.824-.36*(f.ix@f.ix.T))
    costs=K.astype(np.int32)
    args=v,costs,keys,identity,wave
    assert api.init(len(a),1,*(x.ctypes.data for x in args))==len(a)
    qraw=defaultdict(lambda:np.zeros(3))
    for h in I:
        for t,c in direct(h).items():
            if len(t)>5:qraw[t]+=c*source[h]
    verify={}
    for r,n in [(2,6),(3,6),(3,7)]:
        target=states(r)
        pairs=[J for J in combinations_with_replacement(sorted(S),n-r) if z.total(tuple(f.ms[i]for i in J))==z.zero]
        c=np.array(list(map(allcoef,pairs)))
        TT=np.asarray(target,np.uint8);PP=np.asarray(pairs,np.uint8)
        got=np.zeros((len(target),64,3))
        x=api.pull(len(target),len(c),r,n-r,3,*(x.ctypes.data for x in (TT,PP,c,g,got)))
        assert x>0,x
        want=np.zeros_like(got)
        for h,u in qraw.items():
            if len(h)!=n:continue
            for t,w in direct(h).items():
                if len(t)==r:
                    want[target.index(t),sum(K[j]for j in h)]+=gcd4(t)*u*w
        np.testing.assert_allclose(got,want,rtol=1e-11,atol=4e-12)
        assert abs(want).max()>.001
        verify[f'{n}->{r}']=dict(words=len(target),terms=x,peak=abs(want).max(),error=abs(got-want).max())
    api.clear_map()
    return verify
def inspect():
    with lib()as api:
        return {code(E):examine(api,E)for E in selected()}
if __name__=='__main__':
    a=inspect()
    path=stage/'audit.json'
    if '--store'in sys.argv:
        with path.open('x')as g:json.dump(a,g,indent=1);g.write('\n')
    else:
        old=json.loads(path.read_bytes())
        for k,v in a.items():
            for t,r in v.items():
                for b in ['words','terms','peak']:np.testing.assert_allclose(r[b],old[k][t][b],rtol=1e-11)
    print(a)
