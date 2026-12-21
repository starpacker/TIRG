"""Independent, signed, unwhitened product using unlabeled multisets."""
from pathlib import Path
import sys,ctypes as ct,json,gc
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_hodge_product'))
import contract as upstream
from forms import *
from math import comb
from itertools import combinations_with_replacement
def total(h):
    return tuple(sum(v[i]for v in h)for i in range(3))
def mul(h):
    return prod(fac(n)for n in Counter(h).values())
def C(x,H):
    d=len(H)
    if d==0:return hd.e0
    if d==1:return hd.e1
    if d==2:return hd.g(x,*H)
    assert d==3
    return F(-1,6)
def multisets(t):
    for sel in product(*(range(n+1) for n in Counter(t).values())):
        A=[];B=[]
        for (i,n),x in zip(Counter(t).items(),sel):
            A.extend([i]*x);B.extend([i]*(n-x))
        yield tuple(A),tuple(B)
@lru_cache(None)
def rooted(r):
    D=[]
    for W,m in reps():
        if len(W)!=r+1:continue
        for t in set(W):
            L=list(W);L.remove(t)
            D.append((tuple(L),m))
    return D
def common(r,L):
    if not L:
        yield from rooted(r)
    else:
        assert r<=2
        for v in combinations_with_replacement(vectors,r):yield v,1
def terms(t):
    k=total(t)
    assert k in hd.K
    for A,B in multisets(t):
        m,n=len(A),len(B)
        for corn,limit in [('KC',min(3-m,3-n)),('HP',min(4-m,1-n))]:
            for r in range(limit+1):
                if corn=='HP' and n+r!=1:continue
                for J,mult in common(r,t):
                    left=A+J
                    p=total(left)
                    if p not in hd.K:continue
                    right=B+tuple(map(neg,J))
                    if corn=='KC':
                        x=C(p,left);y=K(p,k,right)
                    else:
                        x=P(p,left);y=hd.h(p,k)
                    if not x or not y:continue
                    assert isinstance(x,F) and isinstance(y,F)
                    # The ordinary Wick coefficient multiplied by multiplicity of t.
                    f=F(fac(m+r)*fac(n+r)*mult*mul(t),mul(A)*mul(B)*mul(J)*prod(hd.q[g]for g in J))
                    yield corn,r,x*y*f
def count(t):
    d=len(t)
    n=0
    for i in range(4):
        for j in range(4):
            n+=sum(comb(d,i-r)*fac(i)*fac(j)//fac(r)*123**r for r in range(min(i,j)+1)if d==i+j-2*r)
    for i in range(5):
        n+=sum(comb(d,i-r)*fac(i)//fac(r)*123**r for r in range(min(i,1)+1)if d==i+1-2*r)
    return 12*n
def tests():
    j=(1,0,0);l=(1,1,0);w=(0,0,-2);z=hd.O;b=(0,1,0)
    return [(),(j,), (z,z),(j,l),
        (l,neg(j),z),(b,j,neg(b)),(j,j,neg(j)),
        (z,z,l,b),(w,l,neg(w),neg(l)),(z,j,l,neg(j),b),
        (z,j,neg(j),w,neg(w)),(l,l,l,neg(l),neg(l),neg(l)),
        (l,z,j,b,neg(j),neg(b)),(w,b,neg(w),j,neg(b),l)]
def calculate():
    rows=[]
    for t in tests():
        value=Counter()
        for side,r,x in terms(t):
            value[side+str(r)]+=x
        rows.append((t,value))
        slots.cache_clear()
    gc.collect()
    ans=[];maxerr=F()
    with upstream.library()as lib:
        for t,vals in rows:
            k=total(t);q=sum(vals.values())
            result=(ct.c_int64*2)()
            word=bytes(index[x] for x in t)
            assert not lib.inspect(index[k],word,len(t),result)
            raw,e=result[:]
            assert e==count(t)
            diff=abs(q*upstream.scale-raw)
            assert diff<=e
            maxerr=max(maxerr,diff/e)
            assert abs(q)>F(e,upstream.scale)
            ans.append(dict(inputs=word.hex(),output=index[k],raw=raw,err=e,
                    exact_unit_floor=int((q*upstream.scale)//1),
                    by_coefficient_floor={h:int((x*upstream.scale)//1)for h,x in vals.items()}))
    return dict(tests=ans,worst_ratio=fmt(maxerr))
if __name__=='__main__':
    d=calculate()
    print(d['worst_ratio'])
    p=home/'rows.json'
    if '--store'in sys.argv:
        with p.open('x')as f:json.dump(d,f,indent=1);f.write('\n')
    else:assert d==json.loads(p.read_bytes())
