"""Exact ledger for the original five frames. Never samples a physical movie."""
from pathlib import Path
import json,sys,runpy
from fractions import Fraction as F
import receipt as rc
base=Path(__file__).resolve().parent
dynamic=base.parent
ledger=dynamic.parent/'goal03r4_next'
sys.path.insert(0,str(ledger))
import second_bounds as b
def load(k):return json.loads((dynamic/(k+'.json')).read_bytes())
def quote(a):
    table=load('density_mh_inject/signed/checked')
    inj=load('density_mh_inject/checked')
    upper=[table[x]['both'] for x in 'UV']+[inj['tight']['W']]
    score=rc.support(a['good'],a['bad'],*upper)
    hist=F(score['history'])
    pre=runpy.run_path(str(dynamic/'density_mh_prepmodes/cost.py'))
    D={i:pre['price'](hist,F(4),i,affine=True) for i in 'AB'}
    K=F(load('density_mh_prepmodes/prices')['K'])
    assert K==F('1.469046885552')
    tv=F(score['tv'])+F('9.790348e-6')+F('6.421563e-9')
    src=load('density_mh_label/checked')
    k=F(src['B_drive_information_upper'])
    mix=b.read(ledger/'joint_fiber/price.json')
    S=F(mix['S_upper'])
    t=F(mix['components']['fixed_tail'])
    old=b.read(ledger/'fifth_bounds.json')['joint']
    assert old['failure_union_upper']==src['inherited_failure_union']
    chan={}
    for arm in 'AB':
        d=D[arm]+K*tv
        js=b.up(b.rr(d)*(1-b.iv.exp(-b.R('1.37')))+b.R('1.07')*b.rr(S),18)
        cap=b.caps(d,S,t,k)[arm]
        mu=old['channels'][arm]['trial'] if arm=='A' else dict(observable_mean_lower=src['B_mean_lower'],observable_second_upper=src['B_second'],clip='.48')
        low=F(old['channels']['A']['I'][0] if arm=='A' else '.00003042971703683469')
        x,y=map(F,(mu['observable_mean_lower'],mu['observable_second_upper']))
        assert x*F(mu['clip'])<y and low<=sum(2*(x*x/y)**i/(2*i-1)for i in range(1,8))
        row=b.account({arm+'_projection':mu},arm,low,cap,js+(k if arm=='B' else 0))
        row.update(trial=mu,directional=rc.fmt(D[arm]),Dcap=rc.fmt(d),mix_JS=rc.fmt(js))
        chan[arm]=row
    uu,vv=map(b.D,chan['A']['I'])
    ll,hh=map(b.D,chan['B']['I'])
    risk=F(src['inherited_failure_union'])+F('.00020208')+F('.0004994')+F('.00011144')+F(a['added_risk_up'])
    return dict(status='INCONCLUSIVE',law='passive Gibbs startup, 64 original MH steps, five noisy frames',
                assumptions='upstream conditional arithmetic and ideal auxiliary input model',
                support=score,removed_TV=rc.fmt(tv),B_label=rc.fmt(k),channels=chan,
                contrast=b.audit.contrast(uu,ll,vv,hh),discrete_failure_union_upper=rc.fmt(risk),
                confirmation_opened=False)
if __name__=='__main__':
    assert __debug__
    r=quote(load('density_mh_gate/static'))
    path=base/'joint.json'
    if '--save'in sys.argv:
        with path.open('xb')as f:f.write((json.dumps(r,indent=1)+'\n').encode())
    else:assert r==json.loads(path.read_bytes())
    print(r['support'],r['removed_TV'])
    print([z['I']for z in r['channels'].values()],r['contrast'])
