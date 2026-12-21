"""Direct check via the second polynomial coordinate system."""
from update import new_table,c,score,load,F,here,sys
sys.path.insert(0,str(here.parent/'shifted_audit'))
import recheck as rr
# The script is __main__ here. Only import recheck from shifted_audit.
assert __debug__ and rr.here==here.parent/'shifted_audit'
base=new_table()
def read(name):
    if name=='strong_angular/force':return {k:dict(rms=v) for k,v in base.items()}
    return score.get(name)
c.get=rr.get=read
values=load('diagonal_force/prices')['score']
check={s:F(v['bound']) for s,v in load('tilted/score').items()}
for name,tag in [('next','tilted/split'),('split','shifted/split')]:
    entries=c.run(name)
    for key,vec in load(tag).items():
        k,p=map(int,key.split('_'))
        result=rr.check(k,p,vec,entries[key],True)
        assert result['corners']==8
        check[key]=min(check[key],F(entries[key]['bound']))
assert all(v==F(values[k]) for k,v in check.items())
print('24 reverse score bounds, 192 cones checked in Y,V.')
