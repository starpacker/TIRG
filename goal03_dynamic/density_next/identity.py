"""Separate actual contacts and Wick creation in the same surviving root channel."""
from tree import *
nonzero=sorted(modes-{zero})
pairs0=[(a,neg(a))for a in nonzero if a<neg(a)]
assert len(pairs0)==61
@cache
def branches(a):
    return [(p,total([a,neg(p)]))for p in nonzero if total([a,neg(p)])in nonzero and p<=total([a,neg(p)])]
@cache
def changes(A,z,typ,base,prior):
    # A consists only of active legs. base contains all original roots
    # read so far; a later arrival adds the same multiset to both.
    if typ in ('P3','C'):return events(A,z,typ)
    if typ=='W':
        return [(u,y,d,F(-2000,d))for u,y,d,w in events(A,z,'C')]
    seq=[]
    if typ=='G':
        # Nonzero->3 or zero->(p,-p,0), with one eventual pair removed.
        assert A==base and not prior
        for p,r in pairs0:
            coef=-len(A)-z+F(A.count(p)+A.count(r),2)
            if coef:seq.append((tuple(sorted(A+(p,r))),z,2*q(p),coef))
        return seq
    for j,k in enumerate(A):
        if typ=='B':
            choices=branches(k)
        else:
            assert typ=='L'
            # There must be either exactly the initial roots or that
            # same multiset plus one opposite pair after the second split.
            now=Counter(A[:j]+A[j+1:])
            missing=list((Counter(base)-now).elements())
            excess=list((now-Counter(base)).elements())
            if len(missing)>2 or not missing:continue
            if prior:
                if excess or len(missing)!=2:continue
            elif len(missing)==1:
                assert len(excess)==1
                missing.append(neg(excess[0]))
            elif len(excess)!=2 or total(excess)!=zero:continue
            assert total(missing)==k
            choices=[tuple(missing)]
        for p,r in choices:
            u=replace(A,(j,),(p,r))
            seq.append((u,z+1,q(p)+q(r)+m-q(k),-F(1,1+(p==r))))
    return seq
@cache
def trails(t,arrivals):
    ans=Counter()
    steps=[((),0,(),F(1))]
    base=()
    prior=False
    for typ,incoming in zip(t,arrivals,strict=True):
        base=tuple(sorted(base+incoming))
        nxt=[]
        for a,z,rates,weight in steps:
            k=tuple(sorted(a+incoming))
            for b,y,f,v in changes(k,z,typ,base,prior):
                if v:nxt.append((b,y,rates+(f,),weight*v))
        steps=nxt
        prior|=typ=='C'
    for a,z,r,w in steps:
        if a==base:
            assert z==4
            ans[r[:-1]if t[-1]=='C' else r[:-2]if t[-1]=='W' else r[:-1]]+=w
    return tuple(trim(ans).items())
def schedules0():
    out={}
    for seed in ['G','BL']:
        for kind in ['C','W']:
            raw=(('G','P3','P3')if seed=='G'else ('B','L','P3'))
            if kind=='C':raw=raw+('C',)
            choices=[]
            for p in set(permutations(raw)):
                if p[-1]=='C':continue
                if 'B'in p and p.index('B')>p.index('L'):continue
                if kind=='C' and p.index(seed[0])>p.index('C'):continue
                choices.append(p+('W',)if kind=='W'else p)
            out[seed+kind]=sorted(choices)
    return out
def cells():
    plans=schedules0()
    H=defaultdict(Counter)
    sizes=Counter()
    for T,w in weights().items():
        for p in range(max(T)):
            A=[j for j,v in enumerate(T)if v>p]
            U=-sum((T[j]-p)*q(legs[j])for j in A)
            V=sum(q(legs[j])for j in A)
            early=tuple(sorted((legs[i],x)for i,x in enumerate(T)if x<=p))
            for n in [2,3]:
                for low in combinations_with_replacement(range(max(T)-p),n):
                    prev=max(T)
                    arr=[]
                    for a in (*reversed(low),0):
                        arr.append(tuple(sorted(k for k,v in zip(legs,T)if p+a<v<=prev)))
                        prev=p+a
                    if n==2:arr.append(())
                    for name,tab in plans.items():
                        if (name[-1]=='W')!=(n==2):continue
                        sum0=Counter()
                        for t in tab:
                            for r,fee in trails(t,tuple(arr)):sum0[r]+=fee
                        val=H[name,p,early]
                        for r,f in sum0.items():
                            assert len(r)==n
                            if f:
                                move(val,shape(low,r),w*f*h**(n-1),U,V)
                                sizes[name]+=1
    return {k:trim(v)for k,v in H.items()},sizes
def main():
    import mass
    H,count=cells()
    aggregate=defaultdict(Counter)
    for (key,p,E),row in H.items():
        move(aggregate[key,'direct'],row,1)
        move(aggregate[key,'reverse'],row,1,-sum((p-l)*q(a)for a,l in E),-sum(q(a)for a,l in E))
    return dict(count=count,cells=len(H),monomials=sum(len(v)for v in H.values()),
                price={str(k):mass.enclose(mass.signed(v))for k,v in sorted(aggregate.items())})
if __name__=='__main__':print(json.dumps(main(),indent=1))
