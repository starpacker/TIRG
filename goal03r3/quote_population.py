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
def price(archived,raw):
    assert raw['demo'] is False
    v=convert(raw)
    k=v['kl']
    J=v['upper']['js']
    kap=v['orbit']['kappa']
    rec=archived.copy()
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
    rec['joint_risks']={'earlier_discrete_union':.043684,'weighted':.000124,
        'pupil':.000671,'weakdual':.000767,'ashen_including_prefix':.000638,
        'profile':.000199,'orientation':.000465,'paired':.000112,'paired_preparation':.000453}
    risk=sum(F(str(x)) for x in rec['joint_risks'].values())
    assert risk==F('.047113')
    rec['discrete_failure_union_upper']=float(risk)
    rec['numerical_conditions']+=', plus weakdual/test.md, weakdual/VERIFICATION.md, pupil/THEORY.md, pupil/audit/SYMMETRIC.md, visible/ashen/proof.md, visible/ashen/prefix.md, visible/profile/PROOF.md, weakdual/orbit_flow/PROOF.md and INNOVATION.md, relief/PROOF.md, weighted/THEORY.md, pupil/audit/CENTERED.md and visible/common/freeze.md and their upstream conditions'
    rec['read_decimal_fields_as']='base-10 endpoints including the indicated outward reserves'
    rec['trial_rule']='u = (observable_mean_lower / observable_second_upper) * clipped observable'
    rec['stationary_A_witness_from_discrete_interval']=False
    return rec
if __name__=='__main__':
    print('Historical comparison only, invalidated Gibbs source 053')
    archive=json.loads((root/'DIAGNOSTIC_053.json').read_text())
    v=json.loads((root/'marginal.txt').read_text().splitlines()[-1])
    print(json.dumps(price(archive,v),indent=2))
