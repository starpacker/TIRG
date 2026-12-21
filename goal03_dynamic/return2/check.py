"""Top two homogeneous Wick layers of i_D d R_0^(1) A', before orbit averaging."""
from fractions import Fraction as F
from collections import Counter
from hashlib import sha256
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import sys,json,gzip

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'triangle2'))
import static_price as s
from static_price import f,ball,K,q,sums

unit=10**32
zero=61
assert ball[zero]==(0,0,0) and len(K)==123


def scale(v,c):
    """Multiply integer interval by rational c with directed outward rounding."""
    a,b=v if c>=0 else v[::-1]
    n,d=c.numerator,c.denominator
    return (a*n//d,-((-b*n)//d))


def add(table,key,x):
    a,b=table.get(key,(0,0))
    table[key]=a+x[0],b+x[1]


@lru_cache(None)
def delta(left,right):
    z,(lo,hi)=f.temporal(tuple(sorted(left)),tuple(sorted(right)))
    return (lo-z)*unit//1,-((z-hi)*unit//1)


@lru_cache(None)
def force(i,n,nz=0):
    """Only degrees two and three, including zero output and all zero inputs."""
    assert n in (2,3) and 0<=nz<=n
    # List the mandatory zeros first, then enumerate the other legs as a
    # multiset. Multiplicity is always for the complete n-tuple.
    if nz==n:
        candidates=[(zero,)*n] if i==zero else []
    else:
        candidates=[]
        for P in combinations_with_replacement(range(123),n-nz-1):
            j=s.idof.get(tuple(ball[i][a]-sum(ball[x][a] for x in P) for a in range(3)))
            if j is None or (P and j<P[-1]):
                continue
            candidates.append(tuple(sorted(P+(j,)+(zero,)*nz)))
    terms=[]
    for T in candidates:
        if n==2:
            x,y=T
            v=f.vertex(ball[x],ball[y])*(1 if x==y else 2)
        else:
            x,y,z=T
            v=-F(1,6 if x==z else 2 if x==y or y==z else 1)
        if v:
            terms.append((T,v))
    return tuple(terms)


def split(M):
    for i,T in f.choose(M):
        for n in (2,3):
            for legs,x in force(i,n):
                yield tuple(sorted(T+legs)),x


@lru_cache(None)
def first():
    """H1 keys are (all slots sorted, first differential, second differential)."""
    H={}
    def exterior(M,E,v):
        w=tuple(sorted(M+E))
        assert len(w) in (5,6)
        for i in M:
            for j in E:
                if i<j:
                    add(H,(w,i,j),v)
                elif i>j:
                    add(H,(w,j,i),(-v[1],-v[0]))
    for E,G,J,c in f.pairs():
        E,G,J=map(s.index,(E,G,J))
        M=tuple(sorted(G+J))
        e,m,j=s.Q(E),s.Q(M),s.Q(J)
        for T,v in split(E):
            r=s.Q(T)
            exterior(M,T,scale(delta((e,m,r),(j,)),c*v/(m+r)))
        for T,v in split(M):
            r=s.Q(T)
            exterior(T,E,scale(delta((e,m,r),(j,)),c*v/(e+r)))
        for T,v in split(J):
            block=tuple(sorted(G+T))
            r=s.Q(block)
            exterior(block,E,scale(delta((e,r),(j,s.Q(T))),c*v/(e+r)))
    # energy/trial uses origin minus finite. Here H_tilde=-H_trial.
    trial=json.loads((here.parent/'energy/trial.json').read_bytes())
    for name,M,i,j in [('x',(f.c,f.d),f.a,f.d),('y',(f.d,f.d),f.c,f.a)]:
        lo,hi=map(F,trial[name])
        t=(-hi*unit//1,-(lo*unit//1))
        i,j=s.idof[i],s.idof[j]
        for a,b,sign in [(i,j,1),(j,i,-1)]:
            for n in (2,3):
                for T,v in force(a,n):
                    block=tuple(sorted(s.index(M)+T))
                    exterior(block,(b,),scale(t,sign*v/(s.Q(block)+q[b])))
    return {k:v for k,v in H.items() if v!=(0,0)}


def raw_terms(order=8,minzero=2):
    """Return {(sorted tuple including differential, slot): (Fraction, Fraction)}.

    No group average, no conjugation or exact-form removal. Slot is an index
    (not a position), and zero counts include the differential leg.
    """
    assert __debug__ and order in (7,8) and minzero>=1
    out={}
    for (M,i,j),v in first().items():
        n=order-len(M)+1
        if n not in (2,3):
            continue
        for a,b,sign in ((i,j,1),(j,i,-1)):
            T=f.remove(M,M.index(a))
            need=max(0,minzero-T.count(zero))
            if need>n:
                continue
            for L,c in force(a,n,need):
                w=tuple(sorted(T+L))
                add(out,(w,b),scale(v,sign*c))
    return {key:(F(a,unit),F(b,unit)) for key,(a,b) in out.items() if (a,b)!=(0,0)}


def verify_H():
    """Check dH=0 and the two complete top layers of the archived scalar P."""
    P={}
    closed={}
    for (M,i,j),v in first().items():
        T=list(M)
        T.remove(i)
        T.remove(j)
        for l in T:
            if l in (i,j):
                continue
            w=tuple(sorted((l,i,j)))
            add(closed,(M,w),(-v[1],-v[0]) if i<l<j else v)
        k=sums[i][j]
        if k is None or K[i]==K[j]:
            continue
        add(P,tuple(sorted(T+[k])),scale(v,F(K[i]-K[j],25)))
    assert all(a<=0<=b for a,b in closed.values())
    orb=s.orbits({m:list(v) for m,v in P.items()})
    old=json.loads(gzip.decompress((here.parent/'triangle2/coefficients.json.gz').read_bytes()))
    assert old['unit']=='1e-24' and old['modes']==list(map(list,ball))
    groups=Counter()
    for M,o,*v in old['rows']:
        if len(M)<4:
            continue
        x,y=[sum(v[2*i+j] for i in [2,3,4,6]) for j in [0,1]]
        n,l,u=orb.pop(tuple(M),(o,0,0))
        assert n==o and max(F(l,unit),F(x,s.DEN))<=min(F(u,unit),F(y,s.DEN))
        groups[len(M)]+=1
    assert all(l<=0<=u for n,l,u in orb.values())
    return dict(H1_wedge_keys=len(first()),closedness_intervals=len(closed),
                trial_QA_orbit_checks=dict(sorted(groups.items())),extra_zero_orbits=len(orb))


def verify():
    assert __debug__
    out=verify_H()
    out.update(direction='finite minus origin, +i_D H1, no gauge subtraction',unit=str(F(1,unit)),
               grouping='raw oriented coefficients before averaging, full word includes differential slot')
    twice={}
    for order,m in [(8,2),(7,1)]:
        rows=raw_terms(order,m)
        digest=sha256()
        for (M,i),(a,b) in sorted(rows.items()):
            assert i in M and len(M)==order and M.count(zero)>=m and a<=b
            assert all(sum(ball[t][j] for t in M)==0 for j in range(3))
            digest.update(f'{M} {i} {a} {b}\n'.encode('ascii'))
            # Top contractions of i_D i_D H1 must vanish. At degree 10
            # require at least 5 zeros, at degree 9 require at least 4.
            T=f.remove(M,M.index(i))
            for n in ((2,3) if order==8 else (3,)):
                need=order+n-6-T.count(zero)
                if need>n:
                    continue
                for L,w in force(i,n,max(0,need)):
                    add(twice,tuple(sorted(T+L)),scale((int(a*unit),int(b*unit)),w))
        out[order]=dict(keys=len(rows),zero_hist=dict(sorted(Counter(M.count(zero) for M,i in rows).items())),
                        slot_zero=sum(i==zero for M,i in rows),sorted_sha256=digest.hexdigest(),
                        max_width=str(max(b-a for a,b in rows.values())))
    assert all(a<=0<=b for a,b in twice.values())
    out['double_contraction_zero']=dict(sorted(Counter(len(M) for M in twice).items()))
    return out


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
