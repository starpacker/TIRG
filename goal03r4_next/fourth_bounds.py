"""Four-label B support. No reliance on the additional fifth-column exercise."""
import third_bounds as th
from second_bounds import *
sys.path.insert(0,str(base.parent))
from goal03r4_next.gauge import price
def stage():
    x,d,js,S,t,table=th.stage()
    old3=th.receipt()['without_extra_fifth_column']
    k,risk=price.quote()
    assert k<F(x['certified_inputs']['B_drive_information_upper'])
    budget=F(old3['failure_union_upper'])+risk
    return d,js,S,t,k,budget,table
def receipt():
    assert __debug__
    d,js,S,t,k,budget,table=stage()
    hi=caps(d,S,t,k)
    return dict(status='INCONCLUSIVE',law='discrete passive startup only',
                B_drive_information_upper=fmt(k),support_upper=fmt(d),mixed_JS_upper=fmt(js),
                added_fifth_column=False,confirmation_opened=False,
                joint=assemble(budget,hi,js,k,table))
def display(r):
    y=r['joint']
    z=y['contrast']
    print(y['failure_union_upper'],*[y['channels'][i]['I'] for i in 'AB'])
    print(*(str(z[i])[:19] for i in ['ln_low','ln_high','width','log_A','log_B']))
if __name__=='__main__':
    r=receipt()
    p=base/'fourth_bounds.json'
    if '--emit' in sys.argv:p.write_bytes((json.dumps(r,indent=2)+'\n').encode())
    else:assert read(p)==r
    display(r)
