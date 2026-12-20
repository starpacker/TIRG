"""Two-stage reduction to the constant, the uniform linear leg and visible shell powers."""
from pivot import *
from math import floor
from itertools import product
def image(i,j,r,M):
    out=Counter()
    for a,b,t in ((i,j,r),(j,r,i),(r,i,j)):
        l=sums[a][b]
        if l is None or K[a]==K[b]:continue
        H=M+(t,)
        x=q[t]*(K[a]-K[b])/25
        out[orbit(H+(l,))[0]]+=x
        if neg(l) in H:
            v=list(H)
            v.remove(neg(l))
            out[orbit(tuple(v))[0]]+=x*H.count(neg(l))/q[l]
    return {w:v for w,v in out.items() if v}

def norm(i,j,r,M):
    return F(prod(factorial(v) for v in Counter(M).values()))*sum(q[x]*(1+M.count(x)) for x in (i,j,r))/prod(q[h] for h in M)
@lru_cache(None)
def stage1(w):
    return pivot(w)
def singles(w):
    for i0,j0 in permutations(range(len(w)),2):
        l,r=w[i0],w[j0]
        if not K[l]:continue
        M=tuple(w[k] for k in range(len(w)) if k not in (i0,j0))
        for i in range(123):
            j=sums[l][neg(i)]
            if j is None or K[i]>=K[j] or r in (i,j):continue
            yield (i,j,r,M)

def select(w):
    c=stage1(w)
    if c is not None:
        _,_,r,i,j,M,f=c
        return [(i,j,r,M,1/f)]
    best=None
    for arg in sorted(set(singles(w))):
        data=image(*arg)
        if w not in data:continue
        d=1/data[w]
        seq=[(*arg,d)]
        for v,y in data.items():
            if len(v)<len(w) or v==w:continue
            opt=stage1(v)
            if opt is None:break
            _,_,r,i,j,M,f=opt
            seq.append((i,j,r,M,-y*d/f))
        else:
            cost=len(seq)*sum(norm(i,j,r,M)*z*z for i,j,r,M,z in seq)
            if best is None or cost<best[0]:best=cost,seq
    assert best is not None
    return best[1]
def bracket(x,y):
    z=[a*b for a,b in product(x,y)]
    return [min(z),max(z)]
def add(x,y):
    return [a+b for a,b in zip(x,y)]
def run2():
    assert __debug__
    t={tuple(w):list(map(F,v)) for w,v in json.loads((here/'pivot.json').read_bytes())['residual_Wick']}
    lifts=[]
    for order in (5,4,3):
        for w in sorted(w for w in t if len(w)==order):
            x=t.pop(w)
            diff=Counter()
            for i,j,r,M,b in select(w):
                for v,y in image(i,j,r,M).items():diff[v]+=b*y
                lifts.append((w,i,j,r,M,scale(mul(x,b))))
            assert diff.pop(w)==1
            for v,y in diff.items():
                if y:
                    assert len(v)==order-2
                    t[v]=add(t.get(v,[F(),F()]),mul(x,-y))
    assert all(len(w)<=2 for w in t)
    assert len(t)==6
    U={9:F('.09259'),18:F('.051257'),45:F('.02194'),72:F('.01433')}
    total=[F(),F()]
    at_zero=t[()]
    bound={}
    for w,x in sorted(t.items()):
        if not w:continue
        k=K[w[0]]
        if not k:
            assert w==(61,)
            # At every uniform field the original polynomial and all lifts
            # vanish because the drift curl is zero there.
            assert x[0]<=0<=x[1]
            continue
        else:
            assert w[0]+w[1]==122 and len(w)==2
            n=orbit(w)[1]*2
            assert x[0]>0
            at_zero=add(at_zero,mul(x,-1/q[w[0]]))
            y=[1/(1+k+F('4.313')/2+F('1.631')/(4*n)),U[k]]
        b=bracket(x,y)
        total=add(total,b)
        bound[k]=dict(coefficient=scale(x),factor=scale(y),effect=[fmt(b[0]),fmt(b[1],-1)])
    assert at_zero[0]<=0<=at_zero[1]
    info=json.loads((here.parent/'energy/trial.json').read_bytes())
    margin=F(info['static_part_lower'])+total[0]
    return dict(terms=bound,additional_lifts=len(lifts),static_lower=fmt(total[0]),static_upper=fmt(total[1],-1),
                combined_static_lower=fmt(margin),sufficient_L2_strict=fmt(margin/F('1.278')),
                finite_time_correction=None,physical_sign=None),lifts
if __name__=='__main__':
    result,lifts=run2()
    path=here/'extra.json'
    raw=json.dumps(lifts,separators=(',',':')).encode('ascii')
    if '--write' in sys.argv:path.write_bytes(raw+b'\n')
    else:assert raw==path.read_bytes().strip()
    print(json.dumps(result,indent=1))
