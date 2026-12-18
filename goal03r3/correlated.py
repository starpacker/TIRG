"""Twelve distinct high modes, common low modes. Repeat every marginal stage with --full."""
from combined import F,rr,R,end,root,iv,addpath,run,call,compose
import sys,json
from population import convert
def correction(o,c):
    iv.dps=50
    d=c['shrink']
    assert d==F('.015') and c['delta']<0
    tv=R('3.26155e-8')
    for k in ('','basic_'):
        base=o[k+'joint']
        net=(base+c['delta'])/(1-d)
        assert 0<net<base
        o[k+'unadjusted_joint']=base
        o[k+'joint']=net
        o[k+'kappa']=end(rr(net)/12+tv*(1+iv.log(2/tv)))
    # Hold the support fixed while taking out the rejection credit for this diagnostic.
    o['joint_before_atom']=o['joint']-o['atom_credit']
    o['kappa_before_atom']=o['kappa']-o['atom_credit']/12
    o.update(c)
    print('correlated before normalizing by 12', {k:float(v) for k,v in o.items()})
def calc(full=False):
    addpath('timeblock')
    import window
    old=convert(json.loads((root/'combined.txt').read_text('utf-8').splitlines()[-1]))
    energy=run('energy') if full else old['forms']
    forms=window.primary(energy)
    cols=[z for t in window.ticks for z in forms.raw[t]]
    ef,of=forms.pole(F(1))
    ep,op=forms.pole(F(0))
    d=dict(forms=energy,t4=dict(even=ef,odd=of),prep=dict(even=ep,odd=op))
    if full:
        back=call('back',ef,of)
        d['labels']=call('labels')
        d['back']=run('back',*cols,*(back[k] for k in ('mean','even2','odd2','signed')))
        d['bridge']=run('bridge',*cols)
        d['power']=run('power',*cols)
        atom=run('atom')['credit']
        d['orbit']=run('orbit',*cols,atom)
        assert d['orbit']==old['orbit']
    else:
        for k in ('labels','back','bridge','power','orbit'):d[k]=dict(old[k])
    assert all(d[k]==old[k] for k in d)
    d['triple']=run('readout',*cols,d['bridge']['stop'])
    d['upper']=run('moment',*cols)
    correction(d['orbit'],run('correlation'))
    for prefix in ('','basic_'):
        J=d['upper']['js']+d['orbit'][prefix+'kappa']
        d[prefix+'tails']=call('relief',ep,op,J)
    d['folded']=run('folded',*cols,d['upper']['even'],d['tails']['n48'])
    d['upper']['old_fee_price']=d['upper']['upper_a']
    d['upper']['upper_a']=min(d['folded']['upper'],d['upper']['old_fee_price'])
    return compose(d)
if __name__=='__main__':
    assert __debug__ and sys.argv[1:] in ([],['--full'])
    print(json.dumps(calc(len(sys.argv)>1),default=str))
