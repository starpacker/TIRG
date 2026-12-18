"""The bounded KL support uses D_cap, not an all-test replacement for D_v."""
import second_bounds as prior
from second_bounds import *
def stage():
    hi=F('.000246522100745')
    x,d,S,t=source()
    u=read(base/'first_bounds.json')
    assert F(x['certified_inputs']['A_mixture_dynamic_upper'])==F('.000262754')
    # D_cap = D_* - a (old_dynamic-new_dynamic), a=1/(1-exp(-L))
    dc=up(rr(d)-rr(F('.000262754')-hi)/(1-iv.exp(-R('1.37'))),17)
    js=up(rr(dc)*(1-iv.exp(-R('1.37')))+R('1.07')*rr(S),16)
    s=(base/'a_lower/layer/quote_layer.txt').read_text('utf8').splitlines()[-1]
    assert s.startswith('receipt ')
    data=json.loads(s[8:])
    table=lower_table()
    m,M=F('7.5022339379e-6'),F('.00554235894043')
    assert F(data['mean'])>m and F(data['second'])<M
    table['A']=(m,M,F(6))
    assert 656*iv.exp(-R('15.2'))<R('.000164296275')
    assert 11*iv.exp(-R(32))<R('1.4e-13')
    return x,dc,js,S,t,table
def receipt():
    assert __debug__
    x,d,js,S,t,table=stage()
    y=prior.receipt()
    r=dict(status='INCONCLUSIVE',law='discrete passive startup only',
           support_upper=fmt(d),mixed_JS_upper=fmt(js),
           upper_scope='bounded posterior tests only',confirmation_opened=False)
    for name in ['regular','without_extra_fifth_column']:
        q=x['certified_inputs' if name=='regular' else 'without_extra_fifth_column_assumption']
        budget=F(y[name]['failure_union_upper'])+F('.000164296275')+F('1.4e-13')
        k=F(q['B_drive_information_upper'])
        hi=caps(d,S,t,k)
        assert hi['A']<=F('.002344604660616')
        r[name]=assemble(budget,hi,js,k,table)
    return r
if __name__=='__main__':
    r=receipt()
    p=base/'third_bounds.json'
    if '--emit' in sys.argv:p.write_bytes((json.dumps(r,indent=2)+'\n').encode())
    else:assert read(p)==r
    show(r)
