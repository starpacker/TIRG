"""Orbit counts from the truncated multiset generating function of every conjugacy class."""
from collections import Counter
from itertools import product,permutations
import json,numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
source=here.parent/'density_phase_current'
V=[x for x in product(range(-3,4),repeat=3)if sum(t*t for t in x)<=9]
idx={x:i for i,x in enumerate(V)}
G=[bytes(idx[tuple(x[j]*u for j,u in zip(p,s))]for x in V)+bytes(range(123,256))
   for p in permutations(range(3))for s in product([-1,1],repeat=3)]
assert len(set(G))==48 and all(x==tuple(-a for a in V[122-i])for i,x in enumerate(V))
one=bytes(range(256))
def compose(a,b):return b.translate(a)
def inverse(a):return bytes(a.index(i)for i in range(256))
def trace(g):
    A=np.zeros((9,25,25,25),np.int64)
    A[0,12,12,12]=1
    seen=set()
    for x in range(123):
        if x in seen:continue
        I=[]
        while x not in seen:
            I.append(x);seen.add(x)
            x=g[x]
        assert x==I[0]
        d=len(I)
        q=[sum(V[t][i]for t in I)for i in range(3)]
        for k in range(d,9):
            m=min(k,8-k)*3
            a=[(max(12-m,y),min(13+m,25+y))for y in q]
            if min(r-l for l,r in a)<=0:continue
            A[(k,)+tuple(slice(l,r)for l,r in a)]+=A[(k-d,)+tuple(slice(l-y,r-y)for (l,r),y in zip(a,q))]
    return A[:,12,12,12]
def count():
    todo=set(G)
    vals=np.zeros(9,np.int64)
    classes=[]
    ident=trace(one)
    while todo:
        g=min(todo)
        C={compose(b,compose(g,inverse(b)))for b in G}
        assert C<=todo
        todo-=C
        a=trace(g)
        classes.append([len(C),a.tolist()])
        vals+=a*len(C)
    assert np.all(vals%48==0)
    vals//=48
    for n in (7,8):
        target=json.loads((source/f'rank{n}.json').read_bytes())
        assert [vals[n],ident[n]]==target['counts']
    assert vals[6]==165966
    return dict(fixed=classes,oriented=ident.tolist(),orbit=vals.tolist())
if __name__=='__main__':
    import sys
    c=count()
    print(c['oriented'],c['orbit'])
    dest=here/'counts.json'
    if '--store'in sys.argv:
        with dest.open('x')as f:json.dump(c,f,indent=1);f.write('\n')
    else:assert c==json.loads(dest.read_bytes())
