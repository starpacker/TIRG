"""Reprice the static and conditional direction costs. Import as burn_prices in a fresh process."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
here=Path(__file__).resolve().parent
for lib in ('joint','score_apply','collapse','pair_orbit'):
    sys.path.insert(0,str(here.parent/lib))
import static as st
import lag
sys.path.insert(0,str(here.parent/'pair_orbit'))
import shell
spec=spec_from_file_location('pair_orbit_terms',here.parent/'pair_orbit/check.py')
po=module_from_spec(spec)
spec.loader.exec_module(po)
mm=st.mm
assert __debug__ and mm is shell.mm and lag is po.lag
for module,name in [(lag,'joint'),(shell,'pair_orbit'),(st,'score_apply'),(mm,'collapse')]:
    assert Path(module.__file__).resolve().parent==here.parent/name
out,up=po.out,po.up

def install():
    data=json.loads((here/'transfer.json').read_text())
    for p,rec in data.items():
        r=int(p)
        mm.norms[r]=min(mm.norms[r],F(rec['s'])**r)
        assert len(mm.P[r])==r//2
        for j,row in rec['steps'].items():
            i=int(j)-1
            mm.P[r][i]=min(mm.P[r][i],F(row['gradient']))
        if r>=4:
            last=rec['steps'][str(r//2)]
            for k in mm.K:
                n=lag.n[k]
                price=min(F(last['moment']),F(last['gradient'])/k)/(n*2**(r//2-1))
                row=mm.dt['leg'][str(k)][p]
                row['upper']=out(min(F(row['upper']),up(price,F(1,r))))
    for fn in (mm.angle,mm.item,st.absolute,st.base,shell.item,shell.shell,po.branch,po.field):
        fn.cache_clear()
    po.matrix.clear()
    return mm

def pairs(D,M):
    """D by a,c,d (5 powers), M by physical wave number then degree (both key types accepted)."""
    install()
    lag.D={k:list(map(str,v)) for k,v in D.items()}
    lag.M={str(k):{str(p):list(map(str,v)) for p,v in row.items()} for k,row in M.items()}
    lag.values.cache_clear()
    lag.bound.cache_clear()
    new=po.run()['rows']
    prev=po.load('pair_orbit/checked')['rows']
    assert len(new)==len(prev)==344
    return [{k:out(min(F(a[k]),F(b[k]))) for k in ('drift','gradient')} for a,b in zip(new,prev,strict=True)]

def main():
    install()
    M=mm.run()
    for i,k in enumerate(mm.K):M[k]['2']=[mm.weighted(i,2,j) for j in range(5)]
    radial=[st.radial(j) for j in range(5)]
    D=po.load('score_direct/verified')['Dminus2']
    rows=pairs(D,M)
    old=po.load('pair_orbit/checked')['rows']
    trace=po.load('collapse/account')['moved']['rows']
    costs={k:out(sum(F(r[k])*F(v['variation']) for r,v in zip(rows,trace,strict=True)))
           for k in ('drift','gradient')}
    counts={k:sum(F(r[k])<F(w[k]) for r,w in zip(rows,old,strict=True)) for k in ('drift','gradient')}
    return dict(moments=M,radial=list(map(out,radial)),Dminus2=D,pairs=rows,
                improved=counts,fixed_variation=costs,fields=po.matrix)
if __name__=='__main__':print(json.dumps(main(),indent=1))
