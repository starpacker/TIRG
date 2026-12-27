"""Exact ordered Fourier monomial counts for frozen cameras; no trajectories."""
from pathlib import Path
import json,numpy as np
from camera_phase_control import kmap
def audit():
    rows=[]
    for name in ['A','B']:
        ks=np.asarray(kmap[name],int);K=np.concatenate([ks,-ks]);by=[]
        counts={((0,0),(0,0,0)):1}
        for d in range(1,9):
            N={}
            for (p,c),v in counts.items():
                for i,k in enumerate(K):
                    a=list(c);a[i%3]+=1 if i<3 else -1
                    key=((p[0]+int(k[0]),p[1]+int(k[1])),tuple(a));N[key]=N.get(key,0)+v
            counts=N;C={c:n for (p,c),n in counts.items()if p==(0,0)}
            by.append(dict(degree=d,closed=sum(C.values()),neutral=C.get((0,0,0),0),closure=sum(n for c,n in C.items()if c!=(0,0,0))))
        assert by[0]['closed']==0 and by[1]['closed']==6
        if name=='A':assert by[2]['closed']==0 and by[3]['closure']==24
        else:assert by[2]['closed']==12 and by[3]['closure']==0
        rows.append(dict(camera=name,degrees=by))
    out=dict(scope='exact Fourier translation selection counts, arbitrary frame assignment; no physical samples',rows=rows)
    Path('camera_movie_low_degree_selection_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
