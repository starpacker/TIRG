"""Retain all source, rounding and semigroup margins; replace only the H^-1 fee."""
from paired import *
def tightened():
    b=certificate()
    assert b==read('density_tri_velocity/checked')
    e=F(read('density_tri_velocity/energy')['energy'])
    p=read('density_tri_velocity/price')
    neg=sum(F(v)**2 for v in p['negative'])
    fac=F(p['gain'],10**6)
    cost=sensor.root(neg*e)
    assert cost<F(p['residual_cost'])
    margin=fac*(cost+F(p['source'])+F(p['weight']))+F(b['loss'])
    center=[fac*F(x)for x in p['center']]
    l,r=center[0]-margin,center[1]+margin
    assert l>0
    uu,cc=F(b['denominator']),F(b['clean'])
    c0=F(read('density_tri_visible/direct')['limits'][0])
    return dict(energy=upper(e),residual_half_micro=upper(cost),
                total_cost=upper(margin),pair_limits=[lower(l),upper(r)],
                denominator=b['denominator'],noise_free_denominator=b['clean'],
                noise_free_lower=lower(l*l/cc),lower=lower(l*l/uu),
                instantaneous_noise_free_lower=lower(c0*c0/cc),
                instantaneous_lower=lower(c0*c0/uu))
if __name__=='__main__':
    res=tightened()
    print(json.dumps(res,indent=1))
    if '--store'in sys.argv:
        with (here/'tight.json').open('x')as f:json.dump(res,f,indent=1);f.write('\n')
    else:assert res==read('density_tri_velocity/tight')
