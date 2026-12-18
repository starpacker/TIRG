"""Capture the entire conditional call envelope, using the repaired Gibbs event."""
from fractions import Fraction as F
from pathlib import Path
import sys,json
from mpmath import iv
here=Path(__file__).resolve().parent
old=here.parents[1]/'goal03r3'
sys.path.insert(0,str(old/'source_fix'))
import rebase
clock_inputs=rebase.install()
sys.path.insert(0,str(old/'relief'))
import paired as p
assert p.grid is clock_inputs.grid
def get():
    j=json.loads((old/'joint.txt').read_text('utf8').splitlines()[-1])
    n=F(j['tails']['n48'])
    e,o=map(F,[j['prep'][i] for i in ('even','odd')])
    assert p.end(p.thermal.n48(e,o))==n
    js=F(j['upper']['js'])+F(j['orbit']['kappa'])
    orig=p.pay.profiles
    caps={}
    def intercept(points):
        lines=orig(points)
        integ=p.pay.integrals(points,'KL')
        for (s,h),t in zip(points,integ):
            k=round(float(s.mid)*100)
            assert p.rr(F(k,100)) in s or not (p.rr(F(k,100))<s or s<p.rr(F(k,100)))
            vals=dict(call=p.end(h),linear=p.end(t+p.pay.extreme()))
            if k in lines['JS']:
                C,b=lines['JS'][k]
                vals.update(C=p.end(C),offset=p.end(b))
            caps[k]=vals
        return lines
    p.pay.profiles=intercept
    try:
        out=p.price(n,js)
    finally:p.pay.profiles=orig
    assert all(out[k]==F(v) for k,v in j['tails'].items()),out.keys()
    rebase.guard()
    for k,v in caps.items():
        if 345<=k<=520 and k%10==0:print(k,{u:float(q) for u,q in v.items()})
    return caps
if __name__=='__main__':
    assert __debug__
    v=get()
    raw=json.dumps(v,default=str,sort_keys=True,indent=2)+'\n'
    if '--emit' in sys.argv:
        here.joinpath('tails.json').write_bytes(raw.encode())
    else:assert raw==here.joinpath('tails.json').read_text('utf8')
