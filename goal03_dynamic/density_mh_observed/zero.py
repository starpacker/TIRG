"""Accepted-count affine control. Exact moments of the masked scalar calibration."""
from power import *
from math import comb
def scalar():
    # This is an analytical calibration only, not a replacement gate.
    lam=F('2.67');r=1-lam/1000
    a=F('.975');var=1/lam
    f=(len(modes)-tau)/50
    mu=[f*(1-r**k)/lam for k in range(65)]
    def binom(n,k):return comb(n,k)*a**k*(1-a)**(n-k)
    def prices(N,offset):
        assert len(offset)==N+1
        return lam*(offset[0]**2+sum((y-r*x)**2 for x,y in zip(offset,offset[1:]))/(1-r*r))/2
    const=mu[47]+mu[63]
    ans=Counter()
    for k,n in product(range(49),range(17)):
        w=binom(48,k)*binom(16,n)
        m=mu[k:k+n+1]
        x,y=m[0],m[-1]
        c=r**n
        d=y*y-x*x
        # Var(Y^2-X^2)=4 v^2(1-c^2)+4 v(x^2+y^2-2xyc)
        ans['mean']+=w*d
        ans['second']+=w*(d*d+4*var**2*(1-c*c)+4*var*(x*x+y*y-2*x*y*c))
        plus=[x+y for x,y in zip(m,m[::-1])]
        delta=[x-y for x,y in zip(m,m[::-1])]
        ans['raw']+=w*prices(n,delta)
        ans['fixed']+=w*prices(n,[z-const for z in plus])
        ans['adaptive']+=w*prices(n,[z-plus[0]for z in plus])
        ans['profile']+=w*prices(n,[z-zz for z,zz in zip(plus,plus)])
    low=2*ans['mean']**2/ans['second']
    assert ans['profile']==0<ans['adaptive']<ans['fixed']<low<ans['raw']
    return dict(calibration_only=True,drive=fmt(f),rate=fmt(lam),accept=fmt(a),constant_center=fmt(const/2),
                  **{k:fmt(x)for k,x in ans.items()},uncentered_quotient_lower=fmt(low,False))
if __name__=='__main__':
    data=scalar()
    print(json.dumps(data,indent=1))
    path=folder/'calibration.json'
    if '--write'in sys.argv:
        with path.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(path.read_bytes())==data
