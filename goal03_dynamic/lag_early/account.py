"""Average the Lyapunov bound at the true cut times before Cauchy-Schwarz."""
from fractions import Fraction as F
from itertools import product
from math import prod,factorial,comb
import json
from weighted import s,here
from goal03_dynamic.coupling.products import area,UNIT
def read(name):
    return json.loads((here.parent/(name+'.json')).read_bytes())
def integral(n,degree):
    h=F(1,250)
    rate=[h*(9+(1+2*i)*F('2.974')) for i in range(3)]
    return h**n*sum(comb(n,b)*2**(n-b)*factorial(b)*(-1)**sum(m)*
        prod(x**i for x,i in zip(rate,m))/factorial(3+b+sum(m))
        for b in range(n+1) for m in product(range(degree+1),repeat=3) if sum(m)<=degree)
def main():
    assert __debug__
    d=read('lag_cv/checked')
    e=read('lag_early/weighted')
    l=read('lag_late/pure')
    assert l['p']==l['l']==l['q']=='2' and l['a']=='8'
    assert d['delta']==e['delta']=='23/200'
    assert F(d['t'])==F('.012')
    t=F(d['t'])
    mu=list(map(F,e['weighted_moments']))
    c=list(map(F,d['asc_U_powers']['2']))
    assert c==[t**2*F('30.41')*F('34.41'),2*t*F('34.41'),1]
    upper=[integral(i,8) for i in range(3)]
    lower=[integral(i,9) for i in range(3)]
    assert all(x<=y<=x+F(1,10**15) for x,y in zip(lower,upper))
    assert upper[0]<=area()
    R=F(l['moment'])
    assert F(l['norm'])**2>=R
    Z=sum(x*y for x,y in zip(mu,c))
    point=UNIT*upper[0]*s.rt(R*Z)
    time=sum(x*y*upper[2-j]/t**(2-j) for j,(x,y) in enumerate(zip(mu,c)))
    price=UNIT*s.rt(upper[0]*R*time)
    assert price<point<F('6.20935e-6')
    early=F(read('early_cv/cubic')['early_upper'])
    cost0=F(read('late_cv/fallback')['L_three_halves_upper'])*early*area()*UNIT
    h=read('channel/account')
    return dict(scope='only (a,c,d,d) at (3,0,0,0) with six centered zero legs, r>2h',
        early_unweighted_L3=s.out(early),unweighted_cost=s.out(cost0),
        late_squared=s.out(R),early_weighted_squared_at_3h=s.out(Z),
        time_moments=[[s.out(x,True),s.out(y)] for x,y in zip(lower,upper)],
        integrated_early=s.out(time),uniform_cut_upper=s.out(point),integrated_cut_upper=s.out(price),
        inherited_failure=h['conditional_failure_upper'],additional_draws=0,model='same continuous stationary 3D active box',
        other_channels=None,full_sign=None,reopen=False,gate_D=False)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
