"""Price the common low source and the history, preserving all signed corrections."""
from project import *
from math import factorial
def evaluate(part='density_reprice',info='density_lowplan/checked'):
    src=read(info)
    inv0=read(part+'/inverse')
    out=read(part+'/cross')
    m=read('density_high/checked')['source']
    mat=read('density_high/exact')
    hist=out['histogram']
    n=sum(t for a,t,x in hist)
    assert n==src['output_orbits']==out['rows']
    assert (out['grid'],out['dual_grid'],out['column_grid'])==(P,W,Q)
    assert m['R']==144 and mat['shift']==12 and mat['denominator']==2**70
    minus=sum(F(x*500,(R0-a)*P*P)for a,t,x in hist if a<R0)
    plus=sum(F(5000*x,P*P*(11*a-10*R0))for a,t,x in hist if a>R0)
    delta=sqrt(F(m['entries']))*sqrt(plus+minus)/Q+sqrt(F(m['norm2']))*sqrt(F(n))/(Q*W)
    floor=F(1,4096)-F(mat['row_max'],mat['denominator'])
    assert floor>F(1,8192)
    quad=(sqrt(F(inv0['quadratic']))+(F(inv0['linear_residual'])+delta)*sqrt(1/floor))**2
    assert all(F(factorial(j))/F('2.974')**j<=200**2 for j in range(1,15))
    defect=h.limits(R,C)*sqrt(F(n))*(400*F(src['error_units'],10**25)+F(1,P))
    coef=bounds(F(1,10))
    price=sqrt(coef*(plus-minus+quad))+defect
    history=F(read('density_current_check/checked')['price']['history'])
    caps=read('signed_caps/checked')
    credit=F(read('free_mean/account')['six_zero_dynamic_upper'])
    r6=F('.000001511')
    center=F(src['center'][0])
    upper=lambda x:charge.signed(x,True)
    budgets={k:charge.signed((F(v['partial_lower'])+credit)*10**6+center-price-history-r6)
        for k,v in {'359':caps['ordinary'],**caps['additional']}.items()}
    return dict(unit='1e-6',H=upper(plus),negative=upper(-minus),inverse=upper(quad),
         cross_error=upper(delta),amplitude_error=upper(defect),metric=upper(coef),price=upper(price),
         center_lo=charge.signed(center),history=upper(history),r6=upper(r6),lower=budgets,
         unpriced='orders 7..10 after v6 and time-separated histories with <5 uniform slots',
         full_sign=None,reopen=False,gate_D=False)
if __name__=='__main__':print(json.dumps(evaluate(),indent=1))
