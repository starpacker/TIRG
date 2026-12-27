"""Exact integer camera direct-curl harmonic selection; no physical samples."""
from itertools import combinations,product
from pathlib import Path
import json,numpy as np
from camera_phase_control import kmap,qmap
def canon(k):
    k=tuple(map(int,k)); neg=tuple(-x for x in k);return min(k,neg)
def audit():
    rows=[]
    for name in ['A','B']:
        ks=np.asarray(kmap[name],int); # camera phase model stored matrix maybe 3x2
        assert ks.shape==(3,2)
        full=np.concatenate([ks,-ks]);obs=set(map(canon,full));q=np.asarray(qmap[name],int)
        assert np.array_equal(q@ks,[0,0])
        # Find half-period translation which flips all 3 camera modes.
        half=[a for a in product(range(2),repeat=2)if np.all((ks@np.array(a))%2==1)]
        g={}
        for p,r in combinations(full,2):
            kp=int(p@p);kr=int(r@r)
            if kp==kr:continue
            k=canon(p-r);t=g.setdefault(k,dict(k=list(k),k2=sum(x*x for x in k),observed=k in obs,coefficients=set(),pairs=0))
            t['pairs']+=1;t['coefficients'].add(abs(kp-kr))
        for t in g.values():
            t['coefficients']=sorted(t['coefficients']);t['inside_R3']=t['k2']<=9;t['translation_even_if_A']=bool(half and sum(a*b for a,b in zip(t['k'],half[0]))%2==0)
        direct=[t for t in g.values()if t['observed']]
        assert (name=='A' and len(half)==1 and not direct) or (name=='B' and not half and len(direct)==3)
        rows.append(dict(camera=name,representatives=ks.tolist(),primitive_charge=q.tolist(),half_translation=half,distinct_curl_harmonics=sorted(g.values(),key=lambda t:(t['k2'],t['k']))))
    out=dict(scope='exact camera lattice and unequal-shell direct curl harmonics; no actual conditional expectation data',rows=rows)
    Path('camera_conditional_curl_geometry_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
