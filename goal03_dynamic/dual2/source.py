"""Uncorrected top canonical one-form E + i_D H1 without projection."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import sys,gzip,json
assert __debug__
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'twice'))
sys.path.insert(0,str(here.parent/'return2'))
import exposure as E
import check as R
import static_price as s
assert tuple(E.ball)==tuple(s.ball)
assert tuple(E.Q)==tuple(s.qm)
rot=s.rotations()
unit=10**32
path=here/('seven.json.gz' if '--seven' in sys.argv else 'source.json.gz')


def assemble(n):
    terms=E.raw_terms(n,n-6,unit)
    for (w,i),interval in R.raw_terms(n,n-6).items():
        for j,k in enumerate(interval):
            assert (k*unit).denominator==1
            terms[w][i][j]+=int(k*unit)
    out=defaultdict(lambda:defaultdict(lambda:[0,0]))
    for word,d in terms.items():
        reps=[(tuple(sorted(A[t] for t in word)),A) for A in rot]
        key=min(w for w,a in reps)
        for w,A in reps:
            if w!=key:
                continue
            for t,(l,u) in d.items():
                p=out[key][A[t]]
                p[0]+=l
                p[1]+=u
    return [[w,[[i,l,u] for i,(l,u) in sorted(d.items())]] for w,d in sorted(out.items())]


if __name__=='__main__':
    data=assemble(7 if '--seven' in sys.argv else 8)
    raw=json.dumps(data,separators=(',',':')).encode('ascii')
    if '--write' in sys.argv:
        path.write_bytes(gzip.compress(raw,mtime=0))
    else:
        assert gzip.decompress(path.read_bytes())==raw
    print(json.dumps(dict(orbit_count=len(data),slots=sum(len(d) for w,d in data),denominator=48*unit)))
