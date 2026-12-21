"""Deterministic checks of the improved inequalities in two upstream pricing functions."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
import angles as a
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'strong_score'))
assert __debug__

def source():
    import source as s
    assert not s.cp.price.cache_info().currsize and not s.mm.item.cache_info().currsize
    s.cp.angle=a.curl_angle
    s.mm.angle=a.slot_angle
    z=s.run(s.load('strong_score/plan'))
    prior=s.load('strong_score/source')
    return {k:dict(velocity_new=x['velocity2'],old=prior['values'][k]['velocity2']) for k,x in z['values'].items()}

def force():
    import force as f
    w=f.w
    for mod in (f.measure,f.one,f.x,f.measure.fs,w):
        assert mod.displacement is w.displacement
        mod.displacement=a.displacement
    w.one=f.measure.fs.better
    old=w.load('strong_score/force')
    return {k:dict(rms=f.x.manual(k,'D'),old_rms=old['rms'][str(k)],
                   power4=w.high(k,'D',4,1),old4=old['high'][str(k)]['4'][1]) for k in (9,18,45)}

if __name__=='__main__':
    assert sys.argv[1] in ('force','source')
    print(json.dumps((source if sys.argv[1]=='source' else force)(),indent=1))
