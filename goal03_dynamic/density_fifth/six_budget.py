"""Count all invariant sixth-degree orbits without listing all admissible words."""
from rank import *
def fixed(g,N):
    left=set(range(123))-{qk.Z}
    cycles=[]
    while left:
        slot=left.pop()
        k=g[slot]
        moved=qk.w[slot]
        count=1
        while k!=slot:
            left.remove(k)
            count+=1
            moved+=qk.w[k]
            k=g[k]
        cycles.append((count,moved))
    # At intermediate degree j, a completion to zero momentum needs
    # |p| <= min(3j,3(N-j)). N<=8 guarantees no base-64 carry.
    bounds=[]
    for j in range(N+1):
        r=3*min(j,N-j)
        bounds.append({qk.code(x) for x in product(range(-r,r+1),repeat=3) if sum(a*a for a in x)<=r*r})
    state=[Counter() for i in range(N+1)]
    state[0][0]=1
    for n,p in cycles:
        for j in range(n,N+1):
            for w,v in state[j-n].items():
                u=w+p
                if u in bounds[j]:state[j][u]+=v
    return [row[0] for row in state]
from itertools import product
def burn(N):
    assert 1<=N<=8
    fixed_n=[fixed(g,N) for g in qk.trans]
    targets=fixed_n[qk.trans.index(next(g for g in qk.trans if g[:123]==bytes(range(123))))]
    sums=list(map(sum,zip(*fixed_n)))
    assert all(x%48==0 for x in sums)
    orbits=[x//48 for x in sums]
    return {i:dict(raw=targets[i],orbits=orbits[i],with_zeros=sum(orbits[:i+1]),all_targets=sum(targets[:i+1]))
            for i in range(N+1)}
def shapes(N):
    reachable=set()
    for (E,M),states in src.inputs().items():
        for S in states:
            for x in set(S):
                old=remove(S,(x,))
                for A,C0 in set(splits(old,3)):
                    if len(A)>N+len(E)+len(M):continue
                    for B,J,_,_ in routes(A,E,M,N):
                        if N-len(B)+len(C0)+len(J)<=3:reachable.add(B)
    @cache
    def count(p,n):
        choices=qk.replacement(p,n)
        return len(choices),len({qk.rate(v) for v,_ in choices})
    rows=defaultdict(Counter)
    for B in reachable:
        r=N-len(B)
        n,d=count(-sum(qk.w[i] for i in B),r)
        rows[r]['keys']+=1
        rows[r]['productive']+=int(n>0)
        rows[r]['rates']+=d
        rows[r]['suffixes']+=n
    return dict(rows=dict(sorted(rows.items())),total_suffixes=sum(x['suffixes'] for x in rows.values()),
          rates=sum(x['rates'] for x in rows.values()))
def run():
    b=burn(8)
    assert b[4]['with_zeros']==782 and b[5]['with_zeros']==10745 and b[5]['all_targets']==467909
    install()
    return dict(burnside=b,six=shapes(6))
if __name__=='__main__':print(json.dumps(run(),indent=1))
