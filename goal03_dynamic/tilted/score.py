"""Replay both centred reverse-score proposals at the new costs."""
from install import here,sys,load,json,F
sys.path.insert(0,str(here.parent/'shifted'))
import cert as c
from functools import cache
@cache
def get(name):
    alias={'jac_cost/checked':'tilted_jac/checked','shifted_audit/row':'tilted_jac/row',
           'strong_score/units':'shifted/units'}
    if name=='strong_angular/force':
        return {k:dict(rms=row) for k,row in load('tilted/single').items()}
    if name=='strong_angular/source':
        return {k:dict(velocity_new=v['velocity2']) for k,v in load('tilted/source')['values'].items()}
    if name=='shifted/next':return load('tilted/split')
    return load(alias.get(name,name))
def run():
    c.get=get
    if '--propose' in sys.argv:
        import search
        return {f'{k}_{p}':search.solve(k,p) for k in (9,18,45) for p in (4,3,2,1)}
    old=c.run('split')
    new=c.run('next')
    assert len(old)==len(new)==12
    return {k:dict(fixed=old[k],candidate=v,bound=c.up(min(F(old[k]['bound']),F(v['bound']))))
            for k,v in new.items()}
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
