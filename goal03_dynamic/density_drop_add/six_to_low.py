"""Standalone signed interval transfer from degree six to degrees two through five."""
from pathlib import Path
from operator import index
import importlib.util
import sys
here=Path(__file__).resolve().parent
def _load():
    path=here.parent/'density_drop'/'drop.py'
    spec=importlib.util.spec_from_file_location('tirg_density_drop',path)
    module=importlib.util.module_from_spec(spec)
    before=sys.path[:]
    try:spec.loader.exec_module(module)
    finally:sys.path[:]=before
    assert module.base==path.parent
    return module
d=_load()
q=d.q
units=10**18

def transfer(data,out_scale=units):
    """Apply one B=D(-A)^-1 to a degree-six table and keep only output ranks <=5.

    Keys are canonical bytes. Input endpoints must be integers giving physical
    coefficients times 10**6 times 10**18, BEFORE division by the OU rate.
    Return canonical bytes mapping to outward integer endpoint tuples in units
    of physical coefficients times 10**6 times out_scale. No old subtraction.
    """
    out_scale=index(out_scale)
    if out_scale<=0:raise ValueError('out_scale must be positive')
    raw={}
    merged={}
    def flush():
        for H,(a,b)in raw.items():d.add(merged,q.canon(H),a,b,1)
        raw.clear()
    for H,(a,b)in data.items():
        if not isinstance(H,bytes) or len(H)!=6 or max(H)>=123 or q.canon(H)!=H or q.mom(H)!=q.zero:
            raise ValueError('Expected canonical degree-six zero-momentum bytes')
        a,b=index(a),index(b)
        if a>b:raise ValueError('Reversed interval')
        if not a and not b:continue
        x,y=d.fixed(a*d.unit,b*d.unit,units*q.rate(H))
        d.collapse(raw,H,x,y)
        if len(raw)>200000:flush()
    flush()
    out={}
    for H,(a,b)in merged.items():
        assert a<=b and 2<=len(H)<=5 and q.mom(H)==q.zero
        if a or b:out[H]=d.fixed(a*out_scale,b*out_scale,d.den)
    return out
