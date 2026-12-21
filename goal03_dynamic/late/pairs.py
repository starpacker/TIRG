"""Extend conditional direction and path estimates to the certified anisotropic Lyapunov majorant."""
from pathlib import Path
import sys,json
from importlib.util import spec_from_file_location,module_from_spec
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'shifted'))
spec=spec_from_file_location('shifted_apply',here.parent/'shifted/apply.py')
a=module_from_spec(spec)
spec.loader.exec_module(a)
spec=spec_from_file_location('decay_lag_price',here.parent/'decay_lag/price.py')
p=module_from_spec(spec)
spec.loader.exec_module(p)
a.u.l.Q=a.b.po.Q=p.Q
assert __debug__ and a.b.po.lag is a.u.l
plain=a.u.run
def improve():
    tab=a.u.load('strong_score/force')
    for key,v in a.load('joint_forces/force_checked').items():
        power=key[0]
        name=key[1:-1]
        j=int(key[-1])
        if power=='4':
            r=tab['high'][str(a.u.l.labels[name])]['4']
            r[j]=str(min(a.F(r[j]),a.F(v['upper'])))
        else:
            r=tab[{'2':'two','3':'one'}[power]][name][j]
            r['upper']=str(min(a.F(r['upper']),a.F(v['upper'])))
    return plain()
a.u.run=improve
if __name__=='__main__':
    print(json.dumps(a.run(),indent=1))
