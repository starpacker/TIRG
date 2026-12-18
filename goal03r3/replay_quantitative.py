"""Conditional four-endpoint certificate. No sampling or changed physical law."""
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
import sys,json,argparse
from population import convert,up,fl
from replay_corrected import root,env,checks,run
import audit_window,replay_correlated
stages=['perimeter/check','perimeter/pool --test','gate_pair/assess',
        'gate_pair/independent','weakdual/prefix_credit/check','weakdual/prefix_credit/retention',
        'orthogonal/powerloss/check','orthogonal/powerloss/rejection','orthogonal/powerloss/moments_h2']
def audit():
    for s in stages:run(s)
def receipt(data):
    x,v=replay_correlated.posterior(data)
    iv.dps=45
    R=iv.mpf
    old=convert(json.loads((root/'correlated.txt').read_text('utf-8').splitlines()[-1]))
    for k in ('even','odd'):
        assert 0<v['prep'][k]<old['prep'][k] and 0<v['t4'][k]<old['t4'][k]
    assert v['bridge']['trial']==old['bridge']['trial'] and v['bridge']['stop']>old['bridge']['stop']
    for k in ('power','triple'):assert v[k]['second']<old[k]['second']
    assert v['back']['signed']==old['back']['signed']
    assert v['triple']['mean']>old['triple']['mean']
    assert v['upper']['dynamic']==F('.000262754')
    o=v['orbit']
    assert o['prefix']<0 and o['delta']==old['orbit']['delta']
    for k in ('','basic_'):
        assert 0<o[k+'joint']<o[k+'unadjusted_joint']
        assert o[k+'kappa']<old['orbit'][k+'kappa']
        tv=R('3.26155e-8')
        r=lambda f:R(f.numerator)/f.denominator
        assert r(o[k+'kappa'])+R('1e-40')>r(o[k+'joint'])/12+tv*(1+iv.log(2/tv))
        assert v[k+'tails']['n48']==v['tails']['n48']
    assert v['upper']['even']<old['upper']['even']
    assert abs(v['upper']['js']-v['upper']['even']*F('.799'))<F('1e-40')
    x['certified_inputs'].update(A_mixture_dynamic_upper=fl(v['upper']['dynamic']),
        B_joint_before_sign_correlation_upper=fl(up(o['unadjusted_joint'],11)),
        B_sign_adjustment_upper=fl(up(o['delta'],11)),B_sign_factor=fl(1-o['shrink']),
        B_prefix_adjustment_upper=fl(up(o['prefix'],11)),
        B_joint_if_removing_full_rejection_credit_upper=fl(up(o['joint']-o['atom_credit']/(1-o['shrink']),11)))
    risks=x['joint_risks']
    risks.update(gate_moment=.000132,correlated_signs=.000016702,gate_pair=.000016206,
                 conditional_prefix=.000016702,local_regression=.00009231,pooled_forms=.00049364)
    for n,s,k in ((1,11,'conditional_prefix'),(144,16,'gate_pair'),(4,9,'pooled_forms'),
                  (111,14,'local_regression'),(96,'13.5','gate_moment')):
        assert n*iv.exp(-R(s))<R(str(risks[k]))
    total=sum(F(str(p)) for p in risks.values())
    assert total==F('.009483848')
    x['discrete_failure_union_upper']=fl(total)
    x['without_extra_fifth_column_assumption']['failure_union_upper']=fl(total-F('.0000454'))
    x['numerical_conditions']+=(', orthogonal/readout/PROOF.md, gate_moment/proof.md, weakdual/ising/PROOF.md, '
        'polytope/PROOF.md, perimeter/PROOF.md, gate_pair/proof.md, weakdual/prefix_credit/PROOF.md, '
        'orthogonal/powerloss/PROOF.md, orthogonal/powerloss/JUMP.md')
    x['risk_scope']+=' The two-batch pooled inequalities were derived after collection. They require conditional independence of the newer frozen static stream from the earlier one and simultaneous coverage as specified in perimeter/PROOF.md.'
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
        replay_correlated.audit()
        audit()
    data=json.loads((root/'quantitative.txt').read_text('utf-8').splitlines()[-1])
    result=receipt(data)
    if a.reprice or a.checks:
        fresh=json.loads(run('quantitative')[-1])
        assert receipt(fresh)==result
        assert convert(fresh)==convert(data)
        print('Matched every component at rational precision')
    if a.emit:print(json.dumps(result,indent=2))
    else:
        assert result==json.loads((root/'BASE_QUANTITATIVE.json').read_text('utf-8'))
        print('Matched quantitative certificate',result['contrast'])
if __name__=='__main__':main()
