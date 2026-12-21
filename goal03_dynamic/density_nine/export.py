"""Export normalized Bernstein vectors in density_five/filter.py format."""
from kernel9 import *
sys.path.insert(0,str(here.parent/'density_five'))
import filter as bank
assert bank.g==t.g and bank.N==32 and bank.S==10**28
def packet():
    C,S,H=combine()
    pieces=defaultdict(dict)
    degree=Counter()
    for (i,rem,j),rows in H.items():
        early=tuple(sorted((k.rates[b],s)for b,s in rem if s>=0))
        tag=(k.rates[i],early,j)
        assert len(early)<=2
        for n,row in rows.items():
            key=(0,0,n,0)
            assert key not in pieces[tag]
            assert all(-5*D<=a<=0 and abs(b)<=D//2 and l in (0,1) for a,b,l in row)
            pieces[tag][key]=bank.approx(row)
            degree.update(l for a,b,l in row)
    assert len(pieces)==84 and all(len(v)==7 for v in pieces.values())
    return dict(grid=bank.S,degree=bank.N,count=sum(map(len,pieces.values())),tests=21,
        monomials=sorted(degree.items()),max_error_units=max(v[-1] for row in pieces.values() for v in row.values()),
        pieces=[[tag,[[key,*v]for key,v in sorted(row.items())]]for tag,row in sorted(pieces.items())])
if __name__=='__main__':
    record('channels',channels())
    out=packet()
    record('packet',out)
    print({k:v for k,v in out.items() if k!='pieces'})
