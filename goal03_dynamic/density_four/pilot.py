"""One inverse-OU step for trial generation in fourth-order directions."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_three'))
from setup_cols import *
from heapq import heappush,heapreplace
def source():
    d=read('density_four/four')
    assert sorted(k for k,h,l,r in d['rows'] if k)==['H0','T1']
    t={c.enc(tuple(map(tuple,h))):(F(l),F(r)) for k,h,l,r in d['rows'] if not k}
    assert len(t)==780 and sum(a*b>0 for a,b in t.values())==651
    assert all(k==c.canon(k) and c.mom(k)==c.zero and len(k)==4 and 0<=b-a<=F('1e-31')
                 for k,(a,b) in t.items())
    return t
def space4():
    coeff,control=expanded_space()
    new=source()
    assert not coeff.keys()&new.keys()
    coeff.update(new)
    for k,(a,b) in new.items():
        if a or b:control.setdefault(k,0)
    assert len(control)==1671 and len(coeff)==912
    return coeff,control
def pilot(cap=3000):
    coeff,control=space4()
    new=source()
    update={k:round(F(500*flo,c.rate(k))) for k,(a,b) in new.items() if (flo:=floor_int(a*U*10**6))}
    bins=packed(new,update)
    top=[]
    hist=Counter()
    ranks=Counter()
    nbytes=sum(map(len,bins))
    center=0
    n=0
    for raw in blocks(bins):
        center+=raw.pop(b'',0)
        n+=len(raw)
        for H,x in raw.items():
            v=energy(H,x)
            hist[len(H)]+=v
            if H in control:continue
            ranks[len(H)]+=v
            if len(top)<cap:heappush(top,(v,H))
            elif v>top[0][0]:heapreplace(top,(v,H))
    top.sort(reverse=True)
    return dict(diagnostic_only=True,size=n,packed_bytes=nbytes,center=center/U,initial=sum(hist.values())**.5,
        initial_by_degree=hist,outside=ranks,tail={p:(max(0,sum(ranks.values())-sum(v for v,H in top[:p])))**.5
          for p in [0,50,100,200,400,600,800,1000,1500,2000,3000]},proposed=[k.hex() for v,k in top])
if __name__=='__main__':print(json.dumps(pilot(),indent=1))
