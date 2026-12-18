"""Check four endpoints against exact arithmetic and the independent aggregate reconstruction."""
import sys,json,argparse
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
from replay_corrected import root,env,run,checks
from population import convert,up,fl
import audit_window,replay_window
import contextlib,io
from polytope.balance import bound
extra=['gate_moment/verified','gate_moment/validate','weakdual/ising/check',
       'weakdual/ising/sign_price','orthogonal/readout/check','polytope/check']
def audit():
    for s in extra:run(s)
def posterior(data):
    v=convert(data)
    raw=replay_window.receipt(data)
    for prefix in ('','basic_'):
        t=v[prefix+'tails']
        with contextlib.redirect_stdout(io.StringIO()):
            savings=bound(t,v['upper']['even'],v['orbit'][prefix+'kappa'])
        t.update(savings)
    v['kl']['bh']=v['tails']['upper_b']
    x=replay_window.receipt(v)
    x['certified_inputs'].update(B_posterior_sign_multiplier=fl(v['tails']['sign_coefficient']),
        B_posterior_even_Dv_multiplier=fl(v['tails']['mixture_coefficient']),
        B_before_joint_posterior=raw['conditional_population_intervals']['B']['upper'])
    x['B_tail_formula']='C in B_tail_multiplier_upper sets the hinge only. Use posterior multipliers on Dv and kappa plus offset.'
    basic=v['basic_tails']
    x['without_extra_fifth_column_assumption'].update(B_tail_kink=fl(basic['kink100']/100),
        B_posterior_sign_multiplier=fl(basic['sign_coefficient']),
        B_posterior_even_Dv_multiplier=fl(basic['mixture_coefficient']),
        B_tail_offset_upper=fl(up(basic['offset'],10)))
    return x,v

def receipt(data):
    x,v=posterior(data)
    old=convert(json.loads((root/'combined.txt').read_text('utf-8').splitlines()[-1]))
    for k in ('forms','bridge','prep','power','back','labels'):assert v[k]==old[k]
    assert v['triple']['mean']==old['triple']['mean'] and v['triple']['second']<old['triple']['second']
    o=v['orbit']
    for prefix in ('','basic_'):
        assert old['orbit'][prefix+'joint']==o[prefix+'unadjusted_joint']
        assert 0<o[prefix+'joint']<o[prefix+'unadjusted_joint']
        assert o[prefix+'kappa']<old['orbit'][prefix+'kappa']
        t=iv.mpf('3.26155e-8')
        def r(f):return iv.mpf(f.numerator)/f.denominator
        assert r(o[prefix+'kappa'])+iv.mpf('1e-36')>r(o[prefix+'joint'])/12+t*(1+iv.log(2/t))
    assert v['upper']['even']<old['upper']['even'] and o['delta']<0
    assert v['upper']['js']>=v['upper']['even']*F('.799')-F('1e-40')
    assert iv.exp(-11)<iv.mpf('.000016702')
    x['certified_inputs'].update(A_mixture_dynamic_upper=.000310599,
        B_joint_before_sign_correlation_upper=fl(up(o['unadjusted_joint'],11)),
        B_sign_adjustment_upper=fl(up(o['delta'],11)),B_sign_factor=fl(1-o['shrink']))
    x['joint_risks'].update(gate_moment=.000132,correlated_signs=.000016702)
    total=sum(F(str(p)) for p in x['joint_risks'].values())
    assert total==F('.008864990')
    x['discrete_failure_union_upper']=fl(total)
    x['without_extra_fifth_column_assumption']['failure_union_upper']=fl(total-F('.0000454'))
    x['numerical_conditions']+=', orthogonal/readout/PROOF.md, gate_moment/proof.md, weakdual/ising/PROOF.md, polytope/PROOF.md'
    return x
def main():
    parser=argparse.ArgumentParser()
    for k in ('checks','reprice','emit','extra'):parser.add_argument('--'+k,action='store_true')
    a=parser.parse_args()
    assert __debug__ and 'PYTHONOPTIMIZE' not in env
    if a.extra:
        audit()
        return
    if a.checks:
        checks()
        audit_window.validate()
        audit()
    data=json.loads((root/'correlated.txt').read_text('utf-8').splitlines()[-1])
    result=receipt(data)
    if a.reprice or a.checks:
        fresh=json.loads(run('correlated --full')[-1])
        assert receipt(fresh)==result
    if a.emit:print(json.dumps(result,indent=2))
    else:
        assert result==json.loads((root/'BASE_CORRELATED.json').read_text('utf-8'))
        print('Matched correlated-sign certificate',result['contrast'])
if __name__=='__main__':main()
