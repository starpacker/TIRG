"""Exact comparison of two reachable lifts with the support-restricted dual inequality."""
from lift import *
from math import isqrt
def upper(z):
    return F(isqrt(z*10**60//1)+1,10**30)
def read(f):return json.loads((here/f).read_bytes())
def main():
    assert __debug__
    summary={}
    dual=read('dual.json')
    b,eps=F(dual['intercept_lower']),F(dual['penalty_upper'])
    assert sum(dual['column_count'].values())==19841
    for prefix,f,data,st in [('base',PATH,read('combine.json'),read('lift.json')),
                             ('fit',here/'fit.json.gz',read('fitted.json'),read('fitted.json')['static'])]:
        actual,upper_,_=runlift(path=f)
        assert st==json.loads(json.dumps(actual))
        price=upper(sum(F(t['price_proxy']) for t in actual['blocks'].values()))
        lo,hi=[sum(F(v['joint'][j])**2 for v in data['blocks'].values()) for j in (0,1)]
        lower=F(isqrt(lo*10**60//1),10**30)
        condition=F(actual['sufficient_L2_strict'])
        assert lower>=b-eps*price>condition
        summary[prefix]=dict(coefficient_proxy_upper=fmt(price,-1),
            dual_bound_at_proxy_upper=fmt(b-eps*price),
            measured_gamma_two_blocks=[fmt(lower),fmt(upper(hi),-1)],
            static_lower=actual['before_dynamic_lower'],
            sufficient_full_mu_L2=actual['sufficient_L2_strict'])
    return dict(scope='comparison only. Exact static reduction retained for either choice',
         reachable=summary,necessary_proxy_for_gamma_below_4e_minus_6=fmt((b-F('4e-6'))/eps),
         all_polynomial_J_of_degree_at_most_six_gamma_lower=read('../dual2/joint.json')['projected_L2_lower'],
         physical_remainder=None,gate_D=False,reopen=False)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
