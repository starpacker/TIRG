"""Deterministic comparison figures. No physical data, no certification."""
from pathlib import Path
from collections import defaultdict,Counter
from math import prod,sqrt,factorial as fac
from itertools import product
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_phase_time'))
from transfer import defect,K,neg,modes,q as q0
q={k:float(x) for k,x in q0.items()}
def plan(cam,s):
    S=[modes[i]for i in ('adc' if cam=='A'else'ade')]
    V=set(S+[neg(i)for i in S])
    G=defaultdict(float);cost=defaultdict(float)
    for k in S:
        for H,v in defect(k,s).items():
            R=[i for i in H if i not in V];d=len(R)
            if not d:continue
            leg=tuple(sorted(K[i]for i in R))
            w=2*float(v)**2*prod(fac(i)for i in Counter(H).values())/prod(q[i] for i in H)
            charge=w/sum(q[i]for i in R)
            tag=(len(H),d, 0 if max(leg)==0 else 1)
            G[tag]+=w;cost[tag]+=charge
    return {str(i):[G[i],cost[i]] for i in sorted(G)}
if __name__=='__main__':
    for s in (1,-1):
        a=plan('A',s)
        print(s,json.dumps(a))
        print([sum(y) for y in zip(*a.values())])
