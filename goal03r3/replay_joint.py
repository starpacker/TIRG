"""Reprice with thermal and local-curvature safeguards and check the resolution diagnostic."""
from pathlib import Path
from fractions import Fraction as F
import sys,json,argparse,contextlib,io
from decimal import Decimal
from replay_corrected import root,env,run,checks
from population import convert,up,fl
import audit_window,replay_correlated,replay_quantitative,joint_resolution
extra=['perimeter_curved/comparison','partition_arc/recheck','weakdual/thermal/profile_discount --check',
       'orthogonal/ceiling/check','orthogonal/ceiling/hinge .000122194020911 .000240310953896',
       'orthogonal/ceiling/reverse .000122194020911 .000240310953896',
       'weakdual/ceiling_b/check','weakdual/ceiling_b/reverse_b',
       'orthogonal/tilttest/check','orthogonal/tilttest/bound','orthogonal/tilttest/tilts',
       'fiber_gap/verify','fiber_gap/lift']
def audit():
    for name in extra:
        s=run(name)
        def high(prefix):
            r,=[t for t in s if t.startswith(prefix)]
            return Decimal(r.split(', ')[-1].rstrip(']'))
        if name.startswith('orthogonal/ceiling/reverse '):
            assert high('ceiling on a distribution-free')<Decimal('9.36619e-8')
            val,=[r for r in s if r.startswith('clipped A mean upper, second lower')]
            assert Decimal(val.split('[')[2].split(',')[0])>Decimal('.0034999946')
        if name=='weakdual/ceiling_b/reverse_b':
            assert high('ceiling on a distribution-free')<Decimal('.000242103')
            val,=[r for r in s if r.startswith('absolute bridge and clipping')]
            _,u,v,_=val.split()[-4:]
            assert Decimal(u)<Decimal('1.222227e-5') and Decimal(v)>Decimal('1.23410e-6')
        if name=='orthogonal/tilttest/tilts':
            for arm,z in zip('AB',('9.42054e-8','.000366933')):
                assert high(arm+' affine DV ceiling')<Decimal(z)
def get(name):
    return json.loads((root/(name+'.txt')).read_text('utf-8').splitlines()[-1])
def receipt(raw):
    x=replay_quantitative.receipt(raw)
    v=convert(raw)
    old=json.loads((root/'BASE_QUANTITATIVE.json').read_text('utf-8'))
    assert replay_quantitative.receipt(get('quantitative'))==old
    a,t=get('arc'),get('thermal')
    chain=[old,replay_quantitative.receipt(a),replay_quantitative.receipt(t),x]
    for s,f in zip(chain,chain[1:]):
        assert s['discrete_failure_union_upper']==f['discrete_failure_union_upper']
        assert s['contrast']['width_upper']>f['contrast']['width_upper']
        for arm in 'AB':
            old_i=s['conditional_population_intervals'][arm]
            new_i=f['conditional_population_intervals'][arm]
            assert old_i['lower']<=new_i['lower']<new_i['upper']<=old_i['upper']
    a,t=convert(a),convert(t)
    assert a['forms']['even8']==F('.000108313783777') and a['forms']['odd8']==F('.000231954846607')
    for k in ('forms','t4','prep','back','triple','power','upper','folded','bridge'):
        assert t[k]==v[k]
    sys.path.insert(0,str(root/'weakdual/thermal'))
    import profile_discount as pd
    assert Path(pd.__file__).resolve()==root/'weakdual/thermal/profile_discount.py'
    with contextlib.redirect_stdout(io.StringIO()):
        assert pd.th.scale(a['forms'])==t['forms']
        d=pd.adjustments(t['orbit'])
    o=v['orbit']
    for p in ('','basic_'):
        assert o[p+'thermal']==d[p]<0
        assert o[p+'joint']==t['orbit'][p+'joint']+d[p]/(1-o['shrink'])
        assert o[p+'kappa']<t['orbit'][p+'kappa']
    x['certified_inputs'].update(thermal_Z2_lower=1.2929168,thermal_Z1p6_lower=.62632568,
        far_budget_unscaled=5.083e-10,odd_even_square_tail_before_thermal=[9.397e-9,5.057e-9],
        B_thermal_joint_adjustment_upper=fl(up(d[''],13)),basic_B_thermal_joint_adjustment_upper=fl(up(d['basic_'],13)))
    x['numerical_conditions']+=', perimeter_curved/PROOF.md, partition_arc/PROOF.md, weakdual/thermal/PROOF.md'
    x['resolution']=joint_resolution.diagnose(x)
    return x
def main():
    parser=argparse.ArgumentParser()
    for k in ('checks','emit','extra','reprice'):parser.add_argument('--'+k,action='store_true')
    a=parser.parse_args()
    assert __debug__ and 'PYTHONOPTIMIZE' not in env
    if a.extra:
        audit()
        return
    if a.checks:
        checks()
        audit_window.validate()
        replay_correlated.audit()
        replay_quantitative.audit()
        audit()
    raw=get('joint')
    result=receipt(raw)
    if a.reprice or a.checks:
        new=json.loads(run('joint')[-1])
        assert convert(new)==convert(raw)
        assert receipt(new)==result
        print('Every rational component and conditional endpoint reproduced')
    if a.emit:print(json.dumps(result,indent=2))
    else:
        assert result==json.loads((root/'CERTIFICATE.json').read_text('utf-8'))
        print('Matched joint conditional certificate',result['contrast'])
if __name__=='__main__':main()
