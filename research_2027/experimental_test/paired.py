"""Symmetric post hoc comparison at a common line, plus leave-one-prefix-out checks."""
import math,csv,sys
from pathlib import Path
import numpy as np
import frozen as f

def run(out):
    ds={}
    for g in f.GROUPS:
        with (out/(g+'_all.csv')).open() as stream:
            a=list(csv.DictReader(stream))
        with (out/(g+'_pixels.csv')).open() as stream:
            b=list(csv.DictReader(stream))
        assert len(a)==len(b)==f.GROUPS[g][0]
        assert all(x['frames']==y['frames'] and x['source'].split('DLC')[0]==Path(y['movie']).stem
                   and not y['error'] for x,y in zip(a,b))
        z=np.array([[min(float(x['T_logE']),float(x['B_logE']))]+[
            float(y[v].split('/')[-1]) if y[v] else -math.inf for v in list(y)[5:13]] for x,y in zip(a,b)])
        ds[g]=(z,np.array([x['source'].split('_')[0] for x in a]))
    ans=[]
    for extra in (1,10,1000):
        cut=math.log(9*f.M*extra/f.ALPHA)
        row={'extra':extra,'cut':cut}
        for g,(z,days) in ds.items():
            flags=z>=cut
            def counts(q):
                return dict(n=len(q),all_signals=q.sum(0).tolist(),any_image=int(q[:,1:].any(1).sum()),
                            both=int((q[:,0]&q[:,1]).sum()))
            row[g]=dict(total=counts(flags),
                dates={d:counts(flags[days==d]) for d in sorted(set(days))},
                excluded={d:counts(flags[days!=d]) for d in sorted(set(days))})
            assert np.min(abs(z-cut))>1e-5
        ans.append(row)
    f.save(ans,out/'paired.json')
    print([a['cut'] for a in ans])

if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'out'))
