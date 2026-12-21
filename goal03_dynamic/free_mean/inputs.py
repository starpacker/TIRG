"""Reprice in a fresh interpreter without overwriting upstream outputs."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'tilted'))
import install
raw=install.load
assert __debug__ and install.here==here.parent/'tilted'
def load(name):
    if name=='tilted/checked':
        d=raw(name)
        for k,row in raw('free_mean/checked').items():
            d[k]['rows'].extend(row['rows'])
        return d
    if name.startswith('tilted_jac/'):
        return raw('free_mean/jac')[name.split('/')[1]]
    if name in ('tilted/'+k for k in ('mixed','mark','gauss','early','source','terminal',
                                'direct','anchors','force','force_anchors','single','score','pairs')):
        return raw('free_mean/'+name.split('/')[1])
    if name=='diagonal_force/params':return raw('free_mean/single_params')
    if name=='tilted_dual/prepared':return raw('free_mean/prepared')
    return raw(name)
install.load=load
from fields import module
def run():
    tag=sys.argv.pop(1)
    if tag=='jac':
        m=module('tilted_jac/check')
        m.load=m.install.load=load
        return m.run()
    if tag in ('source','direct','terminal','force'):
        import fields as f
        if tag=='source':
            import runpy
            sys.argv.insert(1,tag)
            runpy.run_path(str(Path(f.__file__)),run_name='__main__')
            return
        if tag=='direct':return f.direct()
        return f.group(tag=='force','--propose' in sys.argv)
    if tag in ('mark','gauss','early'):
        sys.argv.insert(1,tag)
        return module('tilted/early').run()
    if tag=='single':
        sys.path.insert(0,str(here.parent/'diagonal_force'))
        import solve
        if '--propose' in sys.argv:
            sys.argv.extend(raw('diagonal_force/params'))
            return solve.run()
        from math import ceil,isqrt
        x=raw('diagonal_force/prices')['force_rms']
        for key,s in solve.run().items():
            k={'a':'9','d':'18','c':'45'}[key[0]]
            j=int(key[1])
            u=F(isqrt(ceil(F(s['upper'])*10**44)-1)+1,10**22)
            x[k][j]=str(min(F(x[k][j]),u))
        return x
    if tag=='score':
        m=module('tilted/score')
        data=m.run()
        for key,prior in raw('diagonal_force/prices')['score'].items():
            data[key]['bound']=m.c.up(min(F(data[key]['bound']),F(prior)))
        return data
    if tag=='pairs':return module('tilted/prices').calculate()
    if tag=='prepared':return module('tilted_dual/prepare').run()
    if tag=='dual':return module('tilted_dual/bound').run()
    if tag=='prices':
        m=module('tilted/prices')
        data=m.final()
        old=raw('diagonal_force/prices')
        for a,b,y in zip(data['pairs'],old['pairs'],raw('free_mean/dual'),strict=True):
            a['drift']=str(min(F(a['drift']),F(y),F(b['drift'])))
            a['gradient']=str(min(F(b['gradient']),F(a['gradient'])))
        for k,r in data['labels'].items():
            assert F(r['center'])==F(old['labels'][k]['center'])
            for label in ('late','late_R','late_M','early','radius'):
                r[label]=str(min(F(r[label]),F(old['labels'][k][label])))
        data['force_rms']=load('tilted/single')
        return data
    raise ValueError(tag)
if __name__=='__main__':
    result=run()
    if result is not None:print(json.dumps(result,indent=1))
