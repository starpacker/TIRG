"""Overlay the frozen 52 cubics, including exact zeros, on all 80 earlier projections."""
from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_select'))
import refit as prev
from refit import *
assert here==home.parent/'density_select'
def extra_source():
    d=read('density_static/cubic')
    assert d['targets']==1177
    t={c.enc(tuple(map(tuple,h))):(F(l),F(u)) for name,h,l,u in d['rows'] if name is None}
    assert len(t)==52 and sum(a*b>0 for a,b in t.values())==40
    assert all(k==c.canon(k) and c.mom(k)==c.zero and len(k)==3 and 0<=b-a<=F('1e-31')
             for k,(a,b) in t.items())
    return t
def initial_space():
    coeff,ctrl=prev.fixed()
    ext=extra_source()
    assert not coeff.keys()&ext.keys()
    coeff.update(ext)
    for H,(l,u) in ext.items():
        if l or u:ctrl.setdefault(H,0)
    assert len(ctrl)==817
    return coeff,ctrl
def residual(t):
    raw=defaultdict(int)
    for h,(a,b) in t.items():
        if not a and not b:continue
        z=floor_int(a*10**6*U)
        raw[h]+=z
        add(raw,h,round(F(500*z,c.rate(h))))
    return raw
def pick(count):
    coeff,control=initial_space()
    raw=residual(extra_source())
    print('diag H',sum(energy(h,x) for h,x in raw.items() if h)**.5,
             'center',raw[b'']/U,file=sys.stderr)
    rank=nlargest(count,((energy(h,v),h) for h,v in raw.items() if h and h not in control))
    print('added',sum(v for v,k in rank)**.5,'other',sum(energy(h,v) for h,v in raw.items() if h
                   and h not in control)**.5,file=sys.stderr)
    return [h.hex() for v,h in rank]
def expanded_space():
    coeff,control=initial_space()
    for h in json.loads((home/'added.json').read_bytes()):
        k=bytes.fromhex(h)
        assert k and k not in control and k==c.canon(k) and c.mom(k)==c.zero
        control[k]=0
    return coeff,control
def deltas():
    d=read('signed_caps/checked')
    return {'359':10**6*F(d['ordinary']['partial_lower']),
            '72':10**6*F(d['additional']['72']['partial_lower'])}
if __name__=='__main__':print(json.dumps(pick(int(sys.argv[1])),indent=1))
