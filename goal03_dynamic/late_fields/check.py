"""Two or three simultaneous nonzero modes in a late field, with centered Y powers."""
from pathlib import Path
from math import prod, comb, factorial as fac, ceil
from fractions import Fraction as F
from collections import Counter
from itertools import product, permutations
from functools import cache
import sys,json
here=Path(__file__).resolve().parent
for lib in ('burn_stein','strong_angular'):
    sys.path.insert(0,str(here.parent/lib))
import burn_prices as bp
import angles
mm=bp.install()
up,out=bp.up,bp.out
assert __debug__ and mm.K==(9,18,45)
alpha='adc'
vectors=dict(a=(1,0,0),c=(1,2,0),d=(-1,-1,0))
q=tuple(k+F('2.974') for k in mm.K)
old_angle=mm.angle
@cache
def best(i,b,tag,r):
    return min(old_angle(i,b,tag,r),angles.slot_angle(i,b,tag,r))
mm.angle=best
mm.item.cache_clear()

def project(label,p,sign):
    v=tuple(s*vectors[label][z] for z,s in zip(p,sign))
    return min(v,tuple(-x for x in v))

@cache
def edges(labels):
    e=Counter(tuple(project(z,p,sg) for z in labels)
              for p in permutations(range(3)) for sg in product((-1,1),repeat=3))
    assert len(set(e.values()))==1 and len(e)==(6 if labels=='dd' else 12)
    ix=[sorted({u[j] for u in e}) for j in range(2)]
    for j,z in enumerate(labels):
        assert len(ix[j])==(3,6,12)[alpha.index(z)]
        assert len(set(Counter(u[j] for u in e).values()))==1
    return tuple((ix[0].index(a),ix[1].index(b)) for a,b in e)

@cache
def compositions(d,n):
    if d==1:return ((n,),)
    return tuple((i,)+a for i in range(n+1) for a in compositions(d-1,n-i))

def rising(d,n):return fac(d+n-1)//fac(d-1)

@cache
def grouped(E):
    # Columns with identical neighbors give independent Gamma multiplicities.
    ix=range(max(i for i,j in E)+1)
    cols=Counter(tuple(sorted(i for i,j in E if j==l)) for l in set(j for i,j in E))
    return tuple(tuple(t for t,k in enumerate(cols) if i in k) for i in ix),tuple(cols.values())

@cache
def coupled_moment(E,p,n):
    # E(sum_i h_i (sum_{j~i} k_j)^p)^n with h,k independent unit exponentials.
    rows,d=grouped(E)
    total=0
    for a in compositions(len(rows),n):
        terms={(0,)*len(d):1}
        for row,ai in zip(rows,a):
            if not ai:continue
            tmp=Counter()
            for inc in compositions(len(row),p*ai):
                m=fac(p*ai)//prod(fac(w) for w in inc)
                for t,v in terms.items():
                    w=list(t)
                    for b,c in zip(row,inc):w[b]+=c
                    tmp[tuple(w)]+=m*v
            terms=tmp
        total+=sum(v*prod(rising(g,b) for g,b in zip(d,t)) for t,v in terms.items())
    return fac(n)*total

@cache
def diagonal(p,n):
    return sum(fac(n)*prod(fac(p*i)//fac(i) for i in a)
               for a in compositions(6,n))

def maximum(d,n):
    return fac(n)*sum(F((-1)**(i-1)*comb(d,i),i**n) for i in range(1,d+1))

def interpolate(moment,p,inv):
    if not p:return F(1)
    assert inv>0
    n=F(p)/inv
    k=int(n)
    return prod(up(moment(j),inv*w) for j,w in ((k,1+k-n),(k+1,n-k)) if w)

@cache
def orbital(labels,m,inv):
    # Bound on the normalized orbit average, excluding 2^(-sum m/2) and q.
    E=edges(labels)
    N=len(E)
    if labels=='dd':
        a=m[1]
        if a<=1:cost=interpolate(lambda n:diagonal(2+a,n),F(1,1+a),inv)
        else:cost=interpolate(lambda n:maximum(N,n),F(4-a,2),inv)
        return cost/N
    a,b=(m[alpha.index(z)] for z in labels)
    if a<b:
        a,b=b,a
        E=tuple((j,i) for i,j in E)
    if (a,b)==(2,2):return F(1,N)
    if a<=1:
        p=1+a-b
        return interpolate(lambda n:coupled_moment(E,p,n),F(1,1+a),inv)/N
    # a=2. After the two row displacements are paid, a maximum remains.
    rows=len(set(i for i,j in E))
    d=N//rows
    power=F(2-b,2)
    if d==1:
        return interpolate(lambda n:maximum(len(set(j for i,j in E)),n),power,inv)/N
    def union(n):
        return rows*rising(d,n) if n else 1
    return min([interpolate(union,power,inv)]+[up(union(n),power/n)
              for n in range(ceil(power/inv),17)])/N

@cache
def scalar(labels,m,g,inv):
    # Alternative: apply Hoelder on the product of the coupling and group.
    active=tuple(z for z in set(labels) if m[alpha.index(z)])
    items=[F(1)]
    E=edges(labels)
    for z in active:
        d=len(set(e[labels.index(z)] for e in E))
        items.append(up(F(1,d),min(1-inv,F(m[alpha.index(z)],2))))
    if len(active)>1:
        items.append(up(F(1,len(E)),min(1-inv,min(F(j,2) for j in m if j))))
    return min(items)*prod(interpolate(fac,F(j,2),inv) for j in g)

def pair(labels,j):
    full=tuple(2*labels.count(z) for z in alpha)
    total=F()
    for m in product(*(range(k+1) for k in full)):
        g=tuple(k-z for k,z in zip(full,m))
        common=up(F(1,2),F(sum(m),2))*prod(up(1/qz,F(t,2)) for qz,t in zip(q,g))
        common*=prod(comb(k,z) for k,z in zip(full,m))
        for i in range(2*j+1):
            n=i+sum(m)
            vals=[]
            for r in range(2,15,2):
                if r<n or (r==n and n!=4+2*j):continue
                inv=1-F(n,r)
                val=min(orbital(labels,m,inv),scalar(labels,m,g,inv))
                vals.append(best(i,0,m,r)*mm.c.zero(2*j-i,inv)*val)
            total+=common*comb(2*j,i)*min(vals)
    return total

def run():
    slots='acdd'
    remaining={slots[a]+slots[b]:''.join(slots[l] for l in range(4) if l not in (a,b))
               for a,b in permutations(range(4),2)}
    assert len(remaining)==7
    # Independent exact checks on Gaussian orbit moments.
    for labels in ('ac','cd','ad'):
        E=edges(labels)
        counts=tuple(Counter(x[t] for x in E) for t in range(2))
        assert coupled_moment(E,1,1)==12
        assert coupled_moment(E,1,2)==144+12+sum(sum(k*k for k in row.values()) for row in counts)
        assert coupled_moment(E,2,1)==sum(rising(k,2) for k in counts[0].values())
    assert diagonal(2,1)==12 and diagonal(2,2)==264 and diagonal(3,1)==36
    powers=range(5)
    fourth={z:[mm.weighted(i,4,j,True) for j in powers] for i,z in enumerate(alpha)}
    triple={z:[mm.weighted(i,0,j,True) for j in powers] for i,z in enumerate(alpha)}
    direct={kl:[out(pair(kl,j)) for j in powers] for kl in sorted(set(remaining.values()))}
    baseline={kl:[out(up(F(fourth[k][j])*F(fourth[l][j]),F(1,2))) for j in powers]
              for kl in direct for k,l in [kl]}
    chosen={ib:[out(min(F(a),F(b))) for a,b in zip(direct[kl],baseline[kl])]
            for ib,kl in remaining.items()}
    return dict(pair=chosen,triple=triple,remaining=remaining,
                direct=direct,baseline=baseline,fourth=fourth)

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
