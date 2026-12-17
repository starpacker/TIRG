"""Isolate legacy formula imports from the withdrawn 053 empirical clock."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from types import ModuleType
import sys
base=Path(__file__).resolve().parents[1]
def add(s):
    sys.path.insert(0,str(base/s))
def guard():
    # In particular calendar_bound.law and the 053 clock/counts file are absent.
    assert not set(sys.modules).intersection({'law','project','replay'})
    if 'calendar_bound' in sys.modules:
        assert getattr(sys.modules['calendar_bound'],'corrected_053',False)
@lru_cache(None)
def install():
    guard()
    add('gibbs_fix')
    import law_new
    assert law_new.verify()
    assert law_new.mu==F('.113344') and law_new.variance==4096*F('2.413e-7')
    add('clock')
    add('../goal03r18')
    import normal
    import clock as c18
    assert Path(c18.__file__).resolve()==base.parent/'goal03r18/clock.py'
    cal=ModuleType('calendar_bound')
    for k in ('cdf','step','iv','R','F','rr','pair','seed','grid_up'):
        setattr(cal,k,getattr(normal,k))
    cal.c18,cal.mu,cal.grid=c18,law_new.mu,law_new.grid
    cal.corrected_053=True
    sys.modules['calendar_bound']=cal
    print('corrected Gibbs law, fresh grid',len(cal.grid),'mu',cal.mu,flush=True)
    guard()
    return cal
def agree(clock):
    c18=install().c18
    assert clock.excess==c18.excess and clock.stops==c18.stops
    guard()
