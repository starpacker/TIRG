"""Recheck both frozen support prices, the motion and second moments and the KL."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import manifest,parallel,data,F,audit
if __name__=='__main__':
    manifest(here)
    checks=[('b_support/modes',),('b_support/fee','b_support/fees'),
            ('b_support/refine','b_support/joint_fees'),
            ('b_support/refine','b_support/motion_fees','--barrier'),
            ('b_posterior/bound','b_posterior/checked'),
            ('b_support/static','b_support/certified'),
            ('b_support/result','b_support/latest'),
            ('b_check/independent','b_check/verified'),
            ('b_noise/causal',),('b_noise/edge',),('b_noise/combine','b_noise/combined'),
            ('b_positive/lower',)]
    if '--full' in sys.argv:
        checks.extend([('b_support/result','b_support/table','joint_fees'),
                       ('b_support/static','b_support/prior','--prior'),('b_positive/graph',)])
    parallel(checks)
    if '--native' in sys.argv:audit('b_support/reprice')
    t=data('b_support/latest')
    assert not any(t[k] for k in ('confirmation','reopen','gate_D','new_physical_draws'))
    assert F(t['camera_KL_nats']['B']['I_0_ss'][0])>F('2.53460513714288581e-6')
    assert t['camera_KL_nats']['A']['I_0_ss'][0]=='0'
    from result import forward_probability
    f=[[(1+i-2*j+1j*(j*i-2))/16 for j in range(3)] for i in range(5)]
    p=forward_probability([f])
    assert 0<p<1 and abs(p+forward_probability([f[::-1]])-1)<1e-13
    print('Stationary continuous B only. Original startup contrast still unresolved.')
