"""Compare full certificate chain, apply an independent reversal and dimension check."""
from fractions import Fraction as F
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import manifest,parallel,data
assert __debug__
def run(full):
    manifest(here)
    manifest(here.parent/'free_mean')
    rows=[('paired_caps/'+k,'paired_caps/'+v) for k,v in (
        ('curve','checked'),('audit','audited'),('quartic','moments'),
        ('second','witness'),('narrow','narrow'),('detect','table'))]
    rows.append((None,'local_residual/verify',*(['--full'] if full else [])))
    if full:
        for x,out in [('.15','ratio'),('1.4','combined')]:
            rows.append(('damped/static','paired_caps/'+out,'62','.138',x))
    parallel(rows)
    tab=data('paired_caps/table')
    w=tab['B_witness']
    a,b=F(w['mean_lower']),F(w['second_upper'])
    assert a>0 and b>a*a
    t=tab['record_B']
    assert F(t['asinh_coefficient_squared'])*b*(b-a*a)==a*a
    assert F(t['stationary_time'])*250==118*(t['n']-1)+4
    assert F(t['Gibbs_time'])*250==118*(t['Gibbs_n']-1)+4+2*t['pad']+12
    for k in 'AB':
        c=tab['camera_KL_nats'][k]
        l,u=map(F,c['I_0_ss'])
        assert 0<=l<u<F(tab['whole_path_KL'][0])
        assert l==(0 if k=='A' else F((2*a*a/b)*10**24//1,10**24))
        for key,law in [('initial_0_ss_minus_0_start','I_0_start'),('direct_0_ss_minus_h_start','I_h_start')]:
            x,y=map(F,c[law])
            assert list(map(F,c[key]))==[l-y,u-x]
    assert not any(tab[k] for k in ('confirmation','gate_D','reopen','new_physical_draws'))
    from detect import forward_probability
    # Fixed algebraic inputs. No physical draws.
    z=[[(1+i-2*j+1j*(j*i-2))/16 for j in range(3)] for i in range(5)]
    p=forward_probability([z])
    assert p!=.5 and abs(p+forward_probability([z[::-1]])-1)<1e-14
    assert forward_probability([z,z[::-1]])==.5
    print('OK. Stationary A still has zero KL lower endpoint.')
if __name__=='__main__':run('--full' in sys.argv)
