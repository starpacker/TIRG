"""Reachable sixth layer. No construction of the ambient polynomial space."""
from pathlib import Path
import sys,gzip
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_fifth'))
import rank
from rank import qk,s,c,F,Counter,json,prod,end,root,defaultdict,cache
assert __debug__ and rank.folder==here.parent/'density_fifth'
def summarize(a,N,save=False):
    old=qk.assemble_input()[1]
    existing={H for H in old if len(H)==N}
    needed=set(existing)
    assert existing<=a.keys()
    rows=[]
    stats=defaultdict(Counter)
    raw,q=F(),F()
    for H,b in sorted(a.items()):
        assert H==qk.canon(H) and len(H)==N and qk.mom(H)==s.zero
        lo=F(b.a,c.SCALE); hi=F(b.b,c.SCALE)
        assert hi-lo<F('1e-31')
        if not lo and not hi:continue
        assert lo*hi>0
        l,r=end(lo,False,31),end(hi,True,31)
        if H in old:
            x,y=old[H]
            assert lo<=y and hi>=x
            needed.remove(H)
        else:
            z=H.count(qk.Z)
            rr=stats[z]
            rr['count']+=1
            w=F(qk.mul(H)*500**N,qk.orbit(H)*prod(qk.q[k] for k in H))
            norm2=max(abs(F(l)),abs(F(r)))**2*10**12*w
            # Floor-safe denominators, then upward homogeneous sums.
            v=10**44
            rr['rms2']+=F(-((-norm2*v)//1),v)
            rr['h2']+=F(-((-norm2*v*500)//qk.rate(H)),v)
        rows.append([H in old,H.hex(),l,r])
    assert not needed
    def fmt(r):
        return dict(count=r['count'],rms=end(root(r['rms2']),True,22),
           Hminus1=end(root(r['h2']),True,22))
    summary=Counter()
    for rr in stats.values():summary.update(rr)
    ambient=qk.read('density_fifth/six_budget')['burnside'][str(N)]
    output=dict(degree=N,ambient=ambient,visited=len(a),nonzero=len(rows),exact_zeros=ambient['with_zeros']-len(rows),
          old=len(existing),raw_unit='physical',norm_unit='1e-6',by_zero={k:fmt(v) for k,v in sorted(stats.items())},
          remaining=fmt(summary))
    if save:
        with (here/('words'+str(N)+'.json.gz')).open('xb') as fp:
            with gzip.GzipFile(filename='',mode='wb',fileobj=fp,mtime=0) as f:
                f.write(json.dumps(rows,separators=(',',':')).encode('ascii'))
    else:
        with gzip.open(here/('words'+str(N)+'.json.gz'),'rt',encoding='ascii') as f:
            assert json.load(f)==rows
    return output
if __name__=='__main__':
    print(json.dumps(summarize(rank.sum_all(6),6,'--write' in sys.argv),indent=1))
