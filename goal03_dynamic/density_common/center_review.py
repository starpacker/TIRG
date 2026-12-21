"""Reconstruct degree reductions from the ordered Wick vertex, checking selected paths."""
from centers import *
from itertools import chain
def simple(H):
    ans=F()
    n=len(H)
    for i,x in enumerate(H):
        rest=H[:i]+H[i+1:]
        for b in range(4):
            for sel in combinations(range(n-1),b):
                C=bytes(rest[j]for j in sel)
                A=bytes(rest[j]for j in range(n-1) if j not in sel)
                for r in range(1+min(3-b,4-len(A))):
                    for U,y in q.vertex(x,C,r):
                        h=A+U
                        ans+=F(y,q.B)*q.S.final(q.dec(h),())*500/q.rate(h)
    return ans*500/q.rate(H)
def checks():
    selected=[H for H in q.assemble_input()[1]if len(H)>=6]
    with gzip.open(base.parent/'density_six'/'words6.json.gz','rt',encoding='ascii') as f:
        allrows=json.load(f)
    selected+= [bytes.fromhex(h)for old,h,l,r in allrows[::4801]]
    for H in selected:assert raw(H)==simple(H)
    atoms={}
    for n in (7,8):
        vv=src.load_terms(n)
        cells={};cases=Counter()
        # Deterministic probes across ranks, survivor size and total rate.
        for B,t,l,h in vv[::379]:
            u=src.suffix(-sum(W[i]for i in B),n-len(B))[t]
            direct=sum(m*raw(B+U) for U,m in u)
            assert direct==F(packed(B,t,n),L**n*(R if n==7 else 1))
            cases[len(B),bool(direct)]+=1
            if direct:cells.setdefault(len(B),next(B+U for U,m in u if raw(B+U)))
        for H in cells.values():
            assert raw(H)==simple(H)
            selected.append(H)
        atoms[n]={str(k):v for k,v in sorted(cases.items())}
    return dict(ordered_vertex_words=dict(Counter(map(len,selected))),
                independently_expanded_rate_atoms=atoms,all_exact=True)
if __name__=='__main__':print(json.dumps(checks(),indent=1))
