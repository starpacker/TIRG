"""Method-specific obstruction at fixed prices, not an upper bound on the physical KL."""
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
import json,sys
root=Path(__file__).resolve().parent
def diagnose(x):
    iv.dps=52
    R=iv.mpf
    def c(v):return R(str(v))
    def lo(z):
        p=10**7
        n=int(float(z.a)*p)-2
        assert n>0 and z>R(n)/p
        return n/p
    def hi(z):
        p=10**7
        n=int(float(z.b)*p)+2
        assert n>0 and z<R(n)/p
        return n/p
    # The additional reverse tests use simultaneous two-sided row guards.
    extra=F('4.569e-8')
    assert 3*iv.exp(-18)<c(float(extra))
    assert x['critical_exponents_identified']==False and x['reopen']==False
    z=x['certified_inputs']
    endpoints=x['conditional_population_intervals']
    actual=[c(endpoints[j]['upper']) for j in 'AB']
    assert z['A_mixture_dynamic_upper']==.000262754
    assert z['A_Dv_multiplier']>=3 and z['B_posterior_even_Dv_multiplier']>=4
    dynamic=R('.000262754')/(1-iv.exp(-R('1.37')))
    floor=[3*dynamic,4*dynamic]
    assert all(v>u for v,u in zip(actual,floor))
    for label,m,M in (('A',0,'.00557'),('B','8.16126e-6','.00000631')):
        obs=x[label+'_projection']
        assert c(obs['observable_mean_lower'])>c(m)
        assert c(obs['observable_second_upper'])<c(M)
    out={}
    for name,pair in [('two_exact_moments_only',('9.36619e-8','.000242103')),
                      ('arbitrary_affine_DV',('9.42054e-8','.000366933'))]:
        caps=list(map(R,pair))
        row={'ceiling_on_lower_formula_only':dict(zip('AB',map(float,pair)))}
        for phrase,price in [('with_published_uppers',actual),('with_dynamic_term_only',floor)]:
            w=[iv.log(u/l) for u,l in zip(price,caps)]
            row[phrase+'_width_lower']=lo(w[0]+2*w[1])
            row[phrase+'_A_log_width_lower']=lo(w[0])
            row[phrase+'_B_log_width_lower']=lo(w[1])
        out[name]=row
    W=c(x['contrast']['width_upper'])
    union=F(str(x['discrete_failure_union_upper']))+extra
    return dict(only_diagnostic=True,additional_failure_upper=float(extra),
                union_including_diagnostics=float(union),
                additional_conditions='orthogonal/ceiling/PROOF.md, weakdual/ceiling_b/PROOF.md, orthogonal/tilttest/PROOF.md',
                methods=out,illustrative_two_point_slope_halfwidth_upper=hi(W/iv.log(10)),
                interpret_as_threshold=False,
                camera_only_examples={'with_finite_order_chosen_in_advance':True,'gap_R_greater_than':2.35,
                'same_two_scalar_marginals':True,'satisfies_MH_dynamics_required':False,
                'used_for_MH_bounds':False,'proof':'fiber_gap/PROOF.md'})
if __name__=='__main__':
    assert __debug__
    x=json.loads((root/('CERTIFICATE.json' if len(sys.argv)==1 else sys.argv[1])).read_text('utf-8'))
    d=diagnose(x)
    if 'resolution' in x:assert d==x['resolution']
    print(json.dumps(d,indent=2))
