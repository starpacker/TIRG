"""Absolute orbit amplitudes of the actual pre-D3 signed records, with no temporal cancellation."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'density_lag_two'))
from pair import *
root0=Path(__file__).resolve().parent
def measure():
    out={}
    for E,src in groups().items():
        info=json.loads(paths(E)[1].read_bytes())
        folder=base/code(E)
        data=json.loads((folder/'vals.json').read_bytes())
        # Distinct time branches for each itinerary. Splitting at this stage
        # loses no signed cancellation inside a (frequency, orbit, mask) cell.
        col=np.array([t[0]for t in data])
        acc=np.zeros((len(src),8))
        for j in range(info['parts']):
            d=np.fromfile(folder/(str(j)+'.raw'),dtype=rawrow)
            word=d['i']>>20
            starts=np.r_[0,np.flatnonzero(word[1:]!=word[:-1])+1]
            a=word[starts]
            n=np.searchsorted(np.array([128**k for k in range(7)]),a,'right')+1
            assert min(n)>=1 and max(n)<=8-len(E)
            source=col[d['i']%2**20]
            V=np.abs(d['v'])
            for r in np.unique(source):
                X=np.add.reduceat(V*(r==source),starts)
                acc[r]+=np.bincount(n,weights=X*X,minlength=8)
        out[code(E)]=np.sqrt(acc).tolist()
        print(code(E),np.round(np.sqrt(acc).sum(0),3),file=sys.stderr,flush=True)
    return out
if __name__=='__main__':print(json.dumps(measure(),indent=1))
