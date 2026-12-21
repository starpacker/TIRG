"""Posterior price for one signed source on the stationary subspace."""
from cross import *
from math import factorial
def signed(x,upper=False):
    a=-((-x)*10**18//1)if upper else x*10**18//1
    y,z=divmod(abs(a),10**18)
    return ('-' if a<0 else '')+str(y)+'.'+str(z).zfill(18)
def compute():
    v=read('density_project/cross')
    M=read('density_high/checked')['source']
    exact=read('density_high/exact')
    inv=read('density_project/inverse')
    p=read('density_overlap/checked')
    assert v['grid']==P and v['dual_grid']==W and v['column_grid']==Q
    assert sum(n for a,n,s in v['histogram'])==v['rows']==p['output_orbits']
    J=bounds(F(1,10))
    base=sum(F(5000*x,P*P*(10*max(a-R0,0)+a))for a,n,x in v['histogram'])
    assert exact['denominator']==2**70 and exact['shift']==12
    margin=F(1,4096)-F(exact['row_max'],exact['denominator'])
    assert margin>F(1,8192)
    ce=sqrt(F(M['entries']))*sqrt(base)/Q+sqrt(F(M['norm2']))*sqrt(F(v['rows']))/(Q*W)
    res=F(inv['linear_residual'])+ce
    inverse=(sqrt(F(inv['quadratic']))+res*sqrt(1/margin))**2
    sigma=h.limits(R,C)
    eq=F(p['error_units'],10**25)
    assert all(F(factorial(j))/F('2.974')**j<=200**2 for j in range(1,15))
    rem=sigma*sqrt(F(v['rows']))*(2*eq*200+F(1,P))
    price=sqrt(J*(base+inverse))+rem
    # The old fee is rounded up separately. Use the raw center instead.
    delta=F(p['center'][0])-price-F(p['history'])
    caps=read('signed_caps/checked')
    credit=F(read('free_mean/account')['six_zero_dynamic_upper'])
    rows={k:signed((F(t['partial_lower'])+credit)*10**6+delta)
      for k,t in {'359':caps['ordinary'],**caps['additional']}.items()}
    return dict(unit='1e-6',metric=up(J),base=up(base),cross_error=signed(ce,True),
             inverse=up(inverse),amplitude_error=signed(rem,True),
             static_fee=signed(price,True),old=p['fee'],new_lower=rows,full_sign=None,
             gate_D=False,reopen=False)
if __name__=='__main__':print(json.dumps(compute(),indent=1))
