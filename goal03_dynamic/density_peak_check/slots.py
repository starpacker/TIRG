"""Compare the finite pre-expansion ledger without generating orbit data."""
from collections import Counter,defaultdict
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fac
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_peak'))
import join as j
assert __debug__ and j.place==here.parent/'density_peak'
def power(n,l):
    s=(n-l)//2
    return F(fac(n),fac(s)*fac(l)*2**s)*F(1000,2974)**s
def support():
    # Necessary counting rules. Allow even inactive legs to be chosen,
    # so this can overinclude paths but cannot exclude a physical path.
    # (nonzero,uniform,first_new_nonzero,contact_count,vertex_sizes)
    states={(4,0,False,0,())}
    for lt in range(3):
        dest=set()
        for a,b,seen,o,sz in states:
            for r in range(4):
                for old,z in enumerate([b,a]):
                    if not z:continue
                    for k in range(r+1):
                        if (old and k==0)or(not old and k==1):continue
                        A=a-old+k
                        B=b-(1-old)+r-k
                        if A==1:continue
                        for p in range((A//2+1)if lt<2 and(seen or k>old) else 1):
                            if A-2*p==1:continue
                            for q in range((B//2+1)if lt<2 else 1):
                                dest.add((A-2*p,B-2*q,seen or k>old,o+p+q,sz+(r,)))
        states=dest
    got={(a+b,b,o,tuple(sorted(v)))for a,b,t,o,v in states if b>=5}
    assert got=={(10,6,0,(3,3,3)),(10,5,0,(3,3,3)),(9,5,0,(2,3,3)),(8,5,1,(3,3,3))}
    return sorted(got)
def ledger():
    tab=j.old.base()
    C8=j.read('density_eight/channels')
    C9=j.read('density_nine/channels')
    cp={l:power(5 if l%2 else 6,l)for l in range(7)}
    assert cp==j.cn
    def array(dataset,k,*key):
        return [F(v)for v in dataset[k][','.join(map(str,key))]]
    def add(w,v,c):return tuple(x+y*c for x,y in zip(w,v))
    def apply(roots,l,endpoint,marks,weight):
        word=j.old.c.enc(list(roots)+[(0,0,0)]*l)
        val,unused,mark=tab[word]
        val=add(val,endpoint,cp[l]*weight)
        for k in roots:
            if k not in marks:continue
            i=j.old.c.id0[k]
            gain=weight*cp[l]/roots.count(k)
            val=add(val,marks[k],gain*F(j.wk.q(k),500))
            mark[i]=add(mark.get(i,(0,0)),marks[k],gain)
        tab[word]=[val,unused,mark]
    for l in range(7):
        root=list(j.wk.legs)
        end=array(C9,'endpoint',9 if l%2 else 6)
        marks={k:array(C9,'propagated',j.wk.q(k),l)for k in root}
        apply(root,l,end,marks,F(1))
    pairs=Counter((k,b)for a,k in enumerate(j.wk.legs)for u,b in enumerate(j.wk.legs)if a!=u)
    for a,k in enumerate(j.wk.legs):
        for u,b in enumerate(j.wk.legs):
            if u==a:continue
            z=tuple(x+y for x,y in zip(k,b))
            key,bq=j.wk.q(k),j.wk.q(b)
            d=2974+j.wk.q(z)+bq-key
            rem=[v for idx,v in enumerate(j.wk.legs)if idx not in (a,u)]
            assert z not in rem
            for l in [1,3,5]:
                end=array(C8,'endpoint',key,bq)
                marks={r:array(C8,'static',key,j.wk.q(r),d,l,bq)for r in rem}
                apply(rem+[z],l,end,marks,F(1,pairs[k,b]))
    # Inspect the pre-expansion input. Do not execute the expensive lift.
    actual={}
    class Stop(Exception):pass
    def receive(x):
        actual.update(x)
        raise Stop()
    fun=j.old.expand
    try:
        j.old.expand=receive
        j.static()
    except Stop:pass
    finally:j.old.expand=fun
    assert actual==tab
    return len(tab)
def check():
    H=j.read('density_nine/packet')
    A=j.read('density_five/packet')
    fees=j.read('density_peak/checked')
    assert H['grid']==A['grid'] and H['degree']==A['degree']
    for (x,row),(y,old),(z,choice)in zip(H['pieces'],A['pieces'],fees['proposal']['pieces'],strict=True):
        assert x==y==z
        assert sorted(tuple(key)for key,w,e in row)==[(0,0,n,0)for n in range(7)]
        assert not any(key[0]==0 for key,w,e in old)
    recovered=j.combine.solve(fees['proposal'],j.read('density_peak/static'),144)
    assert recovered==fees['result']
    return dict(support=support(),static=ledger(),shapes=len(H['pieces']),same_matrix=j.dual(),
                price=recovered['total'],range=recovered['ranges']['inside']['combined'])
if __name__=='__main__':print(json.dumps(check(),indent=1))
