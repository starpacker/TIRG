"""A coupled correction of all leading full contractions on the true stationary law."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from obstruction import record,read,above,floor,below,here,F,Counter,sys,json,prod
sys.path.insert(0,str(here.parent/'cubic_control'))
import quick as c
from itertools import combinations_with_replacement
from math import ceil
assert __debug__ and c.here==here.parent/'cubic_control'
def space():
    words=set()
    for n in range(1,5):
        for u in combinations_with_replacement(range(123),n-1):
            v=c.ix.get(-sum(c.w[i]for i in u),-1)
            if v>=0 and (not u or v>=u[-1]):words.add(c.canon(bytes(u+(v,))))
    assert len(words)==1+10+54+782
    return sorted(words)
def inputs():
    d=read('density_ladder/collapsed')
    assert d['grid']==10**28
    return {bytes.fromhex(w):(x,y)for w,x,y in d['words']}
def make(cols):
    D=[]
    for H in cols:
        a=c.column(H)
        assert F(a.get(b'',0),c.B)==c.S.final(c.dec(H),())
        D.append(a)
    return D
def fit(cols,D,src):
    import numpy as np
    A=np.empty((len(cols),len(cols)))
    for j,col in enumerate(D):
        A[:,j]=[col.get(k,0)/c.B for k in cols]
    b=np.array([src.get(k,(0,))[0]/10**28 for k in cols])
    x=np.linalg.solve(A,-b)
    return [[v.hex(),str(round(y*10**28))]for v,y in zip(cols,x)]
def verify(cols,D,src,weights,hook=None):
    assert [v.hex()for v in cols]==[x for x,y in weights]
    den=c.B*10**28
    assert not set(src).difference(cols)
    r=Counter()
    for k,(a,b)in src.items():r[k]=c.B*a
    for M,(x,y) in zip(D,weights):
        for k,w in M.items():r[k]+=int(y)*w
    zero=F(r.pop(b''),den)
    eps=10**42
    costs=Counter()
    for H,t in r.items():
        a,b=src.get(H,(0,0))
        assert b>=a
        z=max(abs(t),abs(t+c.B*(b-a)))
        v=500**(1+len(H))*c.mul(H)*z*z*eps
        u=c.rate(H)*prod(c.q[i]for i in H)*c.orbit(H)*den*den
        amount=-((-v)//u)
        costs[len(H)]+=amount
        if hook is not None:hook(H,amount,eps)
    E=F(read('density_high/summary')['bands']['144']['energy'])
    err=below(E*F(sum(costs.values()),eps))+F('1e-20')
    return dict(columns=len(cols),words=len(r),center=[floor(zero),above(zero)],
                by_degree={str(i):above(F(x,eps))for i,x in sorted(costs.items())},
                error=above(err),physical=[floor(zero-err),above(zero+err)])
def main():
    cols=space()
    src=inputs()
    D=make(cols)
    if '--fit' in sys.argv:
        t=fit(cols,D,src)
        if '--write'in sys.argv:
            with (here/'weights.json').open('x',encoding='ascii')as fp:
                json.dump(t,fp)
    else:t=read('density_ladder/weights')
    return verify(cols,D,src,t)
if __name__=='__main__':record('price',main())
