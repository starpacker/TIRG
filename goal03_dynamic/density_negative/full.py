"""One solve, symmetric lower-triangle product, then exact signed dual price."""
from low import *
import inverse as inv
import charge
def val(key):
    if key in ('density_project/cross','density_project/solution','density_project/inverse'):
        return read(key.replace('density_project','density_negative'))
    return read(key)
inv.read=val
def compute():
    h0=read('density_project/cross')
    rows=h0['histogram']
    L=sum(F(x*500,(R0-a)*P*P)for a,n,x in rows if a<R0)
    H=sum(F(5000*x,P*P*(11*a-10*R0))for a,n,x in rows if a>R0)
    source=read('density_overlap/checked')
    data=read('density_negative/inverse')
    exact=read('density_high/exact')
    margin=F(1,4096)-F(exact['row_max'],exact['denominator'])
    assert margin>F(1,8192)
    M=read('density_high/checked')['source']
    ce=sqrt(F(M['entries']))*sqrt(H+L)/Q+sqrt(F(M['norm2']))*sqrt(F(h0['rows']))/(Q*W)
    radius=(sqrt(F(data['quadratic']))+(F(data['linear_residual'])+ce)*sqrt(1/margin))**2
    err=F(read('density_project/checked')['amplitude_error'])
    metric=bounds(F(1,10))
    price=sqrt(metric*(H-L+radius))+err
    upper=lambda v:charge.signed(v,True)
    t=F(read('density_current_check/checked')['price']['history'])
    x=F(source['center'][0])-price-t
    caps=read('signed_caps/checked')
    credit=F(read('free_mean/account')['six_zero_dynamic_upper'])
    final={k:charge.signed((F(v['partial_lower'])+credit)*10**6+x)
      for k,v in {'359':caps['ordinary'],**caps['additional']}.items()}
    return dict(unit='1e-6',H=upper(H),negative=upper(-L),inverse=upper(radius),amplitude_error=upper(err),
                cross_error=upper(ce),metric=upper(metric),price=upper(price),history=upper(t),lower=final,
                unpriced=True,full_sign=None,reopen=False,gate_D=False)
if __name__=='__main__':
    if '--trial' in sys.argv:x=inv.proposal(Path(sys.argv[1]))
    elif '--verify' in sys.argv:x=inv.verify(Path(sys.argv[1]))
    else:x=compute()
    print(json.dumps(x,indent=1))
