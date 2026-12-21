"""Exact signed normalization, diagnostics in original F units."""
from pathlib import Path
import json
from fractions import Fraction as F
from kernel import fmt
here=Path(__file__).resolve().parent
def run():
    K=json.loads((here/'kernel.json').read_bytes())
    m=F(json.loads((here.parent/'six_static/checked.json').read_bytes())['abs_upper'])
    a,b=map(F,K['stationary_coefficient'])
    assert 0<a<=b
    for s,q in zip('acd',['11.974','47.974','20.974']):
        r=K['derivative'][s]['after']
        a+=F(q)*F(r['signed'][0])
        b+=F(q)*F(r['signed'][1])
    o,p=map(F,K['raw']['signed'])
    assert max(o,a)<=min(p,b)
    static=m*F(K['stationary_coefficient'][1])
    D=F(K['derivative_total']['variation'][1])
    diagnostic=F('6.20935e-6')
    test=F('.054')
    assert static+test*D<diagnostic
    return dict(reopen=False,gate_D=False,additional_risk=0,
                signed_conservation=[fmt(max(o,a)),fmt(min(p,b),True)],
                raw_to_grouped_lower=fmt(F(K['raw']['variation'][0])/F(K['grouped']['variation'][1])),
                static_abs_upper=fmt(static,True),drift_l1_upper=fmt(D,True),
                actual_drift_price=None,sector_sign=None,full_F_sign=None,
                diagnostic_only=dict(optimistic_reference=str(diagnostic),
                                     hypothetical_common_correlation_cap=str(test),
                                     if_proved_then_sector_upper=fmt(static+test*D,True),
                                     break_even_common_cap_lower=fmt((diagnostic-static)/D)),
                inherited_laws='../channel/account.json')
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=2))
