"""Exact uncontracted support image bounds for the seventh and eighth degrees."""
from six import *
from collections import Counter
@cache
def fresh(t,n):return qk.replacement(qk.w[t],n)
def count(N):
    assert N in (7,8)
    ext=qk.enc(s.legs)
    Bset=defaultdict(set)
    pre=Counter()
    for nr in ((2,3) if N==7 else (3,)):
        nu=N-2-nr
        assert nu in (2,3)
        for i in set(ext):
            old=ext.replace(bytes([i]),b'',1)
            for R,n in fresh(i,nr):
                Y=old+R
                for j in set(Y):
                    pre[nr,nu]+=len(fresh(j,nu))
                    B=qk.canon(Y.replace(bytes([j]),b'',1))
                    Bset[nu].add(B)
    @cache
    def representative(t,n):
        u=qk.replacement(t,n)
        return len(u),len(set(qk.rate(k) for k,v in u))
    rows=defaultdict(Counter)
    for nu,allB in Bset.items():
        for B in allB:
            n,r=representative(-sum(qk.w[i] for i in B),nu)
            rows[nu]['B']+=1
            rows[nu]['words']+=n
            rows[nu]['rates']+=r
    return dict(first_pair_count=sum(pre.values()),by_last=rows,total_B=sum(r['B'] for r in rows.values()),
          total_candidates=sum(r['words'] for r in rows.values()),total_rates=sum(r['rates'] for r in rows.values()))
if __name__=='__main__':print(json.dumps({k:count(k) for k in (7,8)},indent=1))
