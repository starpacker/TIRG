"""Exact lower diagnostic on the new isolated transfer term under the comparison law.
Select the highest Wick degree with at least two uniform legs. Quotient by gradients."""
import sys,json,gzip,math
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial,prod
from pathlib import Path
from pivot import here,q,rot,sums,fmt,neg
assert __debug__
S=10**32

def splits():
    out=defaultdict(list)
    import static_price as s
    lookup={x:i for i,x in enumerate(s.ball)}
    for w in combinations_with_replacement(range(123),3):
        if 61 not in w:continue
        k=tuple(sum(s.ball[i][j] for i in w) for j in range(3))
        if k in lookup:
            out[lookup[k],w.count(61)].append((w,prod(factorial(x) for x in Counter(w).values())))
    return out

def canonical(w):
    z=None
    match=[]
    for g in rot:
        t=tuple(sorted(g[i] for i in w))
        if z is None or t<z:
            z=t
            match=[g]
        elif t==z:
            match.append(g)
    return z,match

def main():
    import static_price as s
    import support
    support.check()
    sp=splits()
    # Only a few coefficients have two zeros, but they can feed the selected
    # outputs with three nonzero inserted legs.
    extra=set()
    data=json.loads(gzip.decompress((here/'pivots.json.gz').read_bytes()))
    if '--both' in sys.argv:
        data.extend(json.loads((here/'extra.json').read_bytes()))
    for w,i,j,r,M,_ in data:
        if len(w)==5 and M.count(61)==2:
            extra.update((i,j,r))
    for i,j,k in combinations_with_replacement([u for u in range(123) if u!=61],3):
        t=s.idof.get(tuple(x+y+z for x,y,z in zip(s.ball[i],s.ball[j],s.ball[k])))
        if t in extra:
            sp[t,0].append(((i,j,k),1+(i==j)+(j==k)+3*(i==j==k)))
    # Accumulate the coefficient of each gradient slot, before symmetry averaging.
    raw=defaultdict(lambda:defaultdict(lambda:[0,0]))
    for w,i,j,r,M,c in data:
        if len(w)!=5:continue
        x,y=map(F,c)
        for t,a,b in ((r,i,j),(i,j,r),(j,r,i)):
            base=M+[t]
            assert t!=61
            for u,v,sign in ((a,b,-1),(b,a,1)):
                for n in range(2-M.count(61),3):
                    for word,mul in sp[u,n]:
                        z=tuple(sorted(base+[v]+list(word)))
                        d=raw[z][v]
                        h=sign*q[t]*S/mul
                        d[0]+=int(min(x*h,y*h)//1)
                        d[1]+=math.ceil(max(x*h,y*h))
    coeff=defaultdict(lambda:defaultdict(lambda:[0,0]))
    for w,entry in raw.items():
        rep,g=canonical(w)
        for u,(lo,hi) in entry.items():
            for A in g:
                d=coeff[rep][A[u]]
                d[0]+=lo
                d[1]+=hi
    # At a fixed full multiset M, the one-form slot v has relative weight q_v/n_v.
    # The squared projected norm is the Gram determinant divided by the gradient norm.
    out=Counter()
    isolated=Counter()
    for w,by in coeff.items():
        m=Counter(w)
        assert len(w)==8 and m[61]>=2
        n=48//len(canonical(w)[1])
        common=F(n*prod(factorial(t) for t in m.values()),(48*S)**2)/prod(q[k] for k in w)
        var=F()
        for u in m:
            for v in m:
                if v>=u:continue
                lo=m[u]*by[v][0]-m[v]*by[u][1]
                hi=m[u]*by[v][1]-m[v]*by[u][0]
                var+=q[u]*q[v]*max(0,lo,-hi)**2/(m[u]*m[v])
        # Downward rounding per orbit. Split rational denominators here.
        value=(common*var*10**44/sum(q[k] for k in w))//1
        out[m[61]]+=value
        if not support.reach(w):isolated[m[61]]+=value
    def lower(x):return fmt(F(math.isqrt(x),10**22))
    return dict(law='gamma ONLY; one term alone, no bound for physical residual',
                monomials_before_average=len(raw),orbits=len(coeff),
                projected_L2_by_uniform_count_lower={j:lower(x) for j,x in out.items()},
                combined_L2_lower=lower(sum(out.values())),
                outside_two_insertions_L2_lower=lower(sum(isolated.values())))
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
