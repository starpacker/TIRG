"""Improved positive envelopes on the SAME displacement coupling. Import in a clean process."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'strong_angular'))
import angles as a
assert __debug__ and Path(a.__file__).resolve().parent==here.parent/'strong_angular'
def load(name):
    return json.loads((here.parent/(name+'.json')).read_bytes())
def set_angles():
    assert not a.monomials.cache_info().currsize
    if getattr(a,'tilted',False):return a
    new=load('tilted/mixed')
    plane=load('tilted/checked')
    for k,d in new.items():
        r=a.inputs[k]
        r['s']=str(min(F(r['s']),F(d['s'])))
        for j,w in d['steps'].items():
            for name in ['moment','gradient']:
                x=r['steps'][j]
                x[name]=str(min(F(x[name]),F(w[name])))
        a.planes[k].extend(plane[k]['rows'])
    a.tilted=True
    return a
def angular_module(D):
    set_angles()
    assert a is D.A and not D.caps.cache_info().currsize
    for p in D.ranks:D.R[p]=F(a.inputs[str(p)]['s'])**p
def set_static(mm):
    set_angles()
    assert not mm.item.cache_info().currsize
    mm.angle=a.slot_angle
    for p,row in a.inputs.items():
        r=int(p)
        mm.norms[r]=min(mm.norms[r],F(row['s'])**r)
        for j,st in row['steps'].items():
            i=int(j)-1
            mm.P[r][i]=min(mm.P[r][i],F(st['gradient']))
        if r>=4:
            v=row['steps'][str(r//2)]
            for k in mm.K:
                cell=mm.dt['leg'][str(k)][p]
                cost=min(F(v['moment']),F(v['gradient'])/k)/(mm.h.sized[k]*2**(r//2-1))
                cell['upper']=str(min(F(cell['upper']),a.power(cost,F(1,r))))
    return mm
