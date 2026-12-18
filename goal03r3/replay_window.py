"""Replay exact stored inputs and reprice in isolated processes when requested."""
import sys,os,json,argparse
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D
from mpmath import iv
from replay_corrected import root,env,run,checks,arithmetic
from population import convert,lo,up,fl
def receipt(raw):
    v=convert(raw)
    out=arithmetic(raw)
    o=v['orbit']
    u=v['upper']
    z=v['forms']
    for tag,n in [('even',0),('odd',1)]:
        assert v['prep'][tag]==z[tag+'0']<=z[tag+'1']<=v['t4'][tag]==z[tag+'8']
    a0=v['back']
    assert a0['mean']==max(a0['weighted_mean'],a0['equal_mean'])
    assert a0['weighted_mean']==(-a0['signed']-a0['cross']-F('.106401'))/10**6
    assert o['channel']<0<o['conjugate']
    correction=o['channel']+o['conjugate']+o['atom_credit']+o.get('prefix',F(0))
    for prefix in ('','basic_'):
        total=(1+o['tau'])*o[prefix+'static']+o[prefix+'storage']+correction+o.get(prefix+'thermal',F(0))
        if 'delta' in o:
            assert o['shrink']==F('.015') and o['delta']<0
            assert total==o[prefix+'unadjusted_joint']
            total=(total+o['delta'])/(1-o['shrink'])
        assert total==o[prefix+'joint']
    assert o['joint']<o['basic_joint'] and o['kappa']<o['basic_kappa']
    assert u['upper_a']==v['folded']['upper']<u['old_fee_price']
    assert u['upper_a']==u['even']*v['folded']['ratio']+v['folded']['fee']
    assert v['basic_tails']['upper_b']>v['tails']['upper_b']
    # Also check the rounded alternative interval, which does not use the extra column event.
    alternative=convert(raw)
    alternative['kl']['bh']=alternative['basic_tails']['upper_b']
    alternative['tails']=dict(alternative['basic_tails'])
    alternative['orbit']['kappa']=o['basic_kappa']
    alternative['orbit']['joint']=o['basic_joint']
    alternative['orbit']['joint_before_atom']=o['basic_joint']-o['atom_credit']
    alternative['orbit']['kappa_before_atom']=o['basic_kappa']-o['atom_credit']/12
    # For the alternative only, the weaker Q <= 2 JS suffices.
    new_q=2*(o['basic_kappa']+u['js'])
    alternative['residual']['qb']=new_q
    alternative['residual']['b']=new_q-alternative['kl']['bl']/2
    basic=arithmetic(alternative)
    out['without_extra_fifth_column_assumption']=dict(
      intervals=basic['conditional_population_intervals'],contrast=basic['contrast'],
      B_drive_information_upper=fl(up(o['basic_kappa'],10)))
    fields=out['certified_inputs']
    fields.update(T4_time_forms_even_odd={s:[fl(z[x+i]) for x in ('even','odd')]
                 for i,s in [('0','pre_only'),('1','post_weight_one_eighth'),('8','all')]},
        A_weighted_cross_upper_micro=fl(up(a0['cross'],10)),
        A_mixture_dynamic_upper=.000379218,A_Dv_upper=fl(up(u['even'],11)),
        A_Dv_multiplier=fl(v['folded']['ratio']),A_log_tail_upper=fl(up(v['folded']['fee'],11)),
        B_orientation_adjustment_upper=fl(up(o['channel'],11)),
        B_initial_conjugate_adjustment_upper=fl(up(o['conjugate'],11)),
        B_joint_before_dividing_by_12_upper=fl(up(o['joint'],11)),
        B_conditional_second_transfer_coefficient=3.4)
    iv.dps=42
    R=iv.mpf
    assert 6*iv.exp(-R('9.5'))<R('.000450')
    assert iv.exp(-10)<R('.0000454') and iv.exp(-12)<R('.000006145')
    # Retain the previously reported union, including the two superseded orientation events.
    out['joint_risks'].update(time_forms=.000450,gate_extension=.000580,
         orientation_channel=.0000454,common_conjugate=.000006145,
         profile_dyadic=.0000454,profile_fifth=.0000454)
    new=sum(F(str(p)) for p in out['joint_risks'].values())
    assert new==F('.008716288')
    out['discrete_failure_union_upper']=fl(new)
    out['without_extra_fifth_column_assumption']['failure_union_upper']=fl(new-F('.0000454'))
    out['numerical_conditions']+=(', timeblock/PROOF.md, gate_soft/proof.md, bundle/PROOF.md, '
        'orthogonal/capacity/PROOF.md, weakdual/channel/PROOF.md, weakdual/conjugate/PROOF.md, '
        'weakdual/excess/PROOF.md, weakdual/focus/PROOF.md')
    out['risk_scope']=('Conditional on the stated simultaneous families. The two dyadic profile '
       'families were proposed after the data existed. Additional row and block numerical '
       'guards for the fifth column apply only to the stronger B bound.')
    return out

def main():
    parser=argparse.ArgumentParser()
    for key in ('checks','emit','reprice'):
        parser.add_argument('--'+key,action='store_true')
    a=parser.parse_args()
    assert __debug__ and 'PYTHONOPTIMIZE' not in env
    if a.checks:
        import audit_window
        checks()
        audit_window.validate()
    data=json.loads((root/'combined.txt').read_text('utf-8').splitlines()[-1])
    record=receipt(data)
    if a.reprice or a.checks:
        fresh=json.loads(run('combined')[-1])
        assert receipt(fresh)==record
    if a.emit:print(json.dumps(record,indent=2))
    else:
        assert record==json.loads((root/'BASE_WINDOW.json').read_text('utf-8'))
        print('Matched time-resolved conditional certificate',record['contrast'])
if __name__=='__main__':main()
