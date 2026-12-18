"""Outward population prices, rounded trial scores and contrast on a common event."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import ceil,floor
import json
from pathlib import Path
getcontext().prec=54
root=Path(__file__).resolve().parent

def convert(a):
    if isinstance(a,dict):return {k:convert(v) for k,v in a.items()}
    return F(a)
def lo(x,d=9):
    n=10**d
    return F(floor(x*n)-1,n)
def up(x,d=9):
    return -lo(-x,d)
def number(x):return D(x.numerator)/D(x.denominator)
def fl(x):return float(number(x))
def price(raw):
    assert __debug__ and F(raw["labels"]["count"])==159
    v=convert(raw)
    k=v['kl']
    J=v['upper']['js']
    kap=v['orbit']['kappa']
    rec=dict(goal='03R.3 discrete reversal defect',baseline='a260a2e4e4c2ee398c1d2bcb80914a3c4ab1bff0',
             status='INCONCLUSIVE',reopen=False,gate_D_passed=False,units='nat per five-frame film',
             target=dict(g=.02,dt=.001,frames=[48,52,56,60,64],initial='passive Gibbs',
                         kernel='original discrete MH proposal shift with passive gate',
                         camera='three matched complex modes and frozen readout noise'),
             valid_population_endpoints='conditional on the listed primitive events and numerical assumptions',
             historical_withdrawal='gibbs_fix/ISSUE.md',physical_trajectories_added=0,held_out_access=False)
    assert k['al']==2*v['back']['mean']**2/v['power']['second']
    assert k['bl']==2*v['triple']['mean']**2/v['triple']['second']
    assert k['ah']==v['upper']['upper_a'] and k['bh']==v['tails']['upper_b']
    if 'prefix' in v['orbit']:
        assert v['t4'] in (dict(even=F('.000110101468677'),odd=F('.0002337901428')),
                         dict(even=F('.000108313783777'),odd=F('.000231954846607')),
                         dict(even=F('.000107512704529'),odd=F('.000230178342317')))
    elif 'forms' in v:
        assert v['t4']==dict(even=F('.000127141552143'),odd=F('.000253938826120'))
    else:
        assert v['t4']==dict(even=F('.000132441733382'),odd=F('.000261850750913'))
    rec['conditional_population_intervals']={}
    price={}
    for arm,tag,source,den,clip in [('A','a','back','power',F('2.36')),('B','b','triple','triple',F('.48'))]:
        mu=lo(v[source]['mean'],14)
        s=up(v[den]['second'],13)
        Q=up(v['residual']['q'+tag],10)
        assert 0<mu*clip<s and 0<Q<1
        assert Q/2+Q**2/12+Q**3/30>=J+(kap if arm=='B' else 0)
        lower=lo(2*mu**2/s,15)
        upper=up(k[tag+'h'],10)
        assert 0<lower<=k[tag+'l']<upper<1
        assert Q>lower/2
        trial=dict(clip=fl(clip),observable_mean_lower=fl(mu),observable_second_upper=fl(s),
                   Q_upper=fl(Q),q=1,residual_upper=fl(up(Q-lower/2,10)),path_comparison_only=False)
        if arm=='B':
            trial.update(normalized_mean_lower=fl(250*mu),raw_period=.004)
        rec[arm+'_projection']=trial
        rec['conditional_population_intervals'][arm]=dict(lower=fl(lower),upper=fl(upper))
        price[arm]=number(lower),number(upper)
    a,A=price['A']
    b,B=price['B']
    # Decimal.ln uses correctly rounded half-even; keep an explicit reserve on the 1e-8 grid.
    low=a.ln()-2*B.ln()
    high=A.ln()-2*b.ln()
    W=high-low
    def outward(x):return fl(up(F(x),8))
    rec['contrast']=dict(definition='ln I_A - 2 ln I_B',lower=-outward(-low),upper=outward(high),
                          width_upper=outward(W),A_log_width_upper=outward((A/a).ln()),
                          B_log_width_upper=outward((B/b).ln()))
    assert W<40 and rec['contrast']['lower']<0<rec['contrast']['upper']
    rec['certified_inputs']=dict(
        T4_even_RMS_upper=fl(up(v['t4']['even'],12)),T4_odd_RMS_upper=fl(up(v['t4']['odd'],12)),
        K_to_H_TV=3.26155e-8,prepared_H_L2_upper=fl(up(v['tails']['n48'],10)),
        signed_A_primary_upper_micro=fl(up(v['back']['signed'])),
        backward_even_upper_micro2=fl(up(v['back']['even2'])),
        backward_odd_upper_micro2=fl(up(v['back']['odd2'])),
        B_stopped_normalized_lower=fl(lo(v['bridge']['stop'],12)),
        even_JS_upper=fl(up(J,10)),B_drive_information_upper=fl(up(kap,10)),
        B_JS_upper=fl(up(kap+J,10)),B_tail_kink=fl(v['tails']['kink100']/100),
        B_tail_multiplier_upper=fl(up(v['tails']['coefficient'])),
        B_tail_offset_upper=fl(up(v['tails']['offset'],10)))

    rec['joint_risks']=risk()
    if 'atom_credit' in v['orbit']:
        from mpmath import iv
        assert iv.exp(-11)<iv.mpf('.000016702')
        assert v['orbit']['joint_before_atom']+v['orbit']['atom_credit']==v['orbit']['joint']
        assert 0<v['orbit']['kappa']<v['orbit']['kappa_before_atom']
        rec['certified_inputs'].update(joint_rejection_credit_lower=fl(lo(-v['orbit']['atom_credit'],12)))
        rec['joint_risks']['rejected_atom']=.000016702
    rec['discrete_failure_union_upper']=float(sum(F(str(x)) for x in rec['joint_risks'].values()))
    rec.update(ideal_static_inputs_required=True,all_operations_interval_certified=False,
        numerical_conditions='VALIDATION.md, gibbs_fix/PROOF.md, source_fix/SOURCES.md, lower_fix/SOURCES.md, gate_lift/README.md, gate_fix/proof.md (corrected portions), visible/common/freeze.md, visible/profile/PROOF.md, weakdual/orbit_flow/INNOVATION.md, weakdual/hidden/PROOF.md, relief/PROOF.md and their cited upstream bounds',
        read_decimal_fields_as='base-10 endpoints including outward reserves',
        trial_rule='u = (observable_mean_lower / observable_second_upper) * clipped observable',
        stationary_A_witness_from_discrete_interval=False,
        critical_exponents_identified=False,measured_slope=None,frozen_absolute_tolerance=None,
        continuous=dict(active_steady_B_lower_cold=3.75156e-12,active_steady_B_lower_original_check=3.865e-12,
             active_steady_B_separate_failure_upper=.00063,active_steady_A_zero_lag_curvature_only=True,
             startup_reliance_on_historical_053_not_allowed=True,used_for_discrete=False,
             startup_A=[0,.003625176],startup_B=[0,.083606088],startup_shared_static_failure_upper=.000531,
             active_steady_A=[0,.026087],active_steady_B=[3.75156e-12,.026087],
             sources=['start_fix/proof.md','../research156/proof.md','cold/REPORT.md']))
    return rec

def risk():
    from mpmath import iv
    iv.dps=50
    R=iv.mpf
    e=lambda t:iv.exp(-R(str(t)))
    # Q(3.93) lower bound via the odd convergent of the Mills continued fraction.
    x=R('3.93')
    r=R(0)
    for j in range(101,0,-1):r=j/(x+r)
    tail=iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)/(x+r)
    a=dict(lower_events=12808*e(17)+4*e(9)+8008*e(17)+2*e(9)+7616*e(18)+32*e(13)
           +6*e(10)+4*3*272*8*e(18)+e(9)+2*e(11)+208*e(14)+2380*e(16),
           reweighted_gate=192*e(11)+576*iv.exp(-393216*tail),
           common=e(7.70),profile=2*e(9.22),orientation=e(8.25)+e(8.5),paired=366*e(15))
    reserve=dict(lower_events=.003058241,reweighted_gate=.00324,common=.000453,profile=.000199,
                 orientation=.000465,paired=.000112)
    assert all(value<R(str(reserve[key])) for key,value in a.items())
    assert sum(F(str(v)) for v in reserve.values())==F('.007527241')
    assert e(9.5)+245*e(13)<R('.00063')
    return reserve

if __name__=='__main__':
    v=json.loads((root/'reduced.txt').read_text().splitlines()[-1])
    print(json.dumps(price(v),indent=2))
