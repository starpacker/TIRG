from pathlib import Path
from fractions import Fraction as F
from math import comb
from functools import cache
import sys,json,os
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from inputs import raw,install,module
assert __debug__
def reduce(graph,checker,*also):
    old=checker.bins
    assert graph.bins is old and not graph.sig.cache_info().currsize
    @cache
    def trim(k,kind):
        assert kind=='D'
        a,b=old(k,kind)
        expected=(checker.shift,-F('.824'),-F(1,2))
        for n in range(3):
            for i in range(n+1):
                v=expected[n]*comb(n,i)
                pure=a[i,0,n-i,1]
                assert len(pure)==2 and all(x==v*v/(k+F('2.974')) for x in pure.values())
                assert b[i,1,n-i,0]=={k:abs(v)}
        reduced=tuple({t:w for t,w in x.items() if t[1]+t[3]>=2} for x in (a,b))
        assert len(a)-len(reduced[0])==len(b)-len(reduced[1])==6
        return reduced
    for mod in (graph,checker,*also):
        assert mod.bins is old
        mod.bins=trim
    return checker.shift

def mark():
    a=install.set_angles()
    sys.path.insert(0,str(here.parent/'strong_score'))
    import mark
    d=mark.d
    for k,row in a.inputs.items():
        i=int(k)
        d.radius[i]=min(d.radius[i],F(row['s'])**i)
        d.energy[i]=min(d.energy[i],F(row['steps']['1']['gradient']))
    import group,params,pricing
    reduce(group,d.tensors,params,pricing)
    ans={}
    for slot,k in enumerate(d.K):
        base,groups=d.slots(slot,'D')
        rows={}
        for r,x in groups.items():
            p=d.proposal(x) if '--propose' in sys.argv else raw('common_mass/mark')[str(k)]['groups'][str(r)]['params']
            rows[r]=dict(params=p,**d.certify(x,p))
        tot=sum(F(v['upper']) for v in rows.values())
        ans[k]=dict(transverse=d.out(tot),groups=rows)
    return ans
def gauss():
    a=install.set_angles()
    sys.path.insert(0,str(here.parent/'early_gauss'))
    c=module('early_gauss/check')
    import orbit
    ell=F('1.974')-orbit.b**2/2-sum(1/(c.M+orbit.K(k)) for k in orbit.ball)/2
    for k,row in a.inputs.items():
        t=c.mov[k]
        t['W0_root']=str(min(F(t['W0_root']),F(row['s'])))
    result={}
    for i in 'adc':
        prior=raw('early_gauss/checked')[i]
        G=[list(map(F,row)) for row in prior['gram']]
        U=[[1,0,2*ell],[0,1,-2*orbit.b],[0,0,0]]
        g=[[sum(u[a]*v[b]*G[a][b] for a in range(3) for b in range(3)) for v in U] for u in U]
        result[i]=dict(force_center=prior['force_center'],ell=str(ell),
            displacement=[dict(m=m,upper=c.out(v),r=r,k=k) for m in range(9)
                         for v,r,k in [c.estimate(m,g)]])
    return result
def early():
    a=install.set_angles()
    sys.path.insert(0,str(here.parent/'strong_score'))
    e=module('strong_score/early')
    install.set_static(e.b.mm)
    f=sys.modules['force']
    ell=reduce(f.w.graph,f.w.upstream)
    for mod in (f.measure,f.one,f.x,f.measure.fs,f.w):
        assert mod.displacement is f.w.displacement
        mod.displacement=a.displacement
    source=e.w.load
    updates={'early_gauss/checked':raw('common_mass/gauss'),'strong_score/mark':raw('common_mass/mark'),
             'burn_stein/transfer':a.inputs}
    for k,rec in source('early_gauss/checked').items():
        target=updates['early_gauss/checked'][k]
        assert ell==F(target['ell'])
        target['rows']=rec['rows']
    e.w.load=lambda k:updates[k] if k in updates else source(k)
    reduced=e.run()
    for i,old in raw('free_mean/early').items():
        assert old['center']==reduced[i]['center']
        for v,w in zip(reduced[i]['rows'],old['rows'],strict=True):
            assert v['gradient']==w['gradient']
            assert F(v['force'])<F(w['force']) and F(v['radius'])<F(w['radius'])
    return reduced
if __name__=='__main__':
    print(json.dumps({'mark':mark,'gauss':gauss,'early':early}[sys.argv[1]](),indent=1))
