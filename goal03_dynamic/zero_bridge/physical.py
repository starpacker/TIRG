"""Price the constant, Y, every pair, and the original three-mode curvature together."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.edge_review.check import rt,out
assert __debug__
def read(n):return json.loads((here.parent/(n+'.json')).read_bytes())
def run():
    m,b=F('2.974'),F('.824')
    legs=[i for i in product(range(-3,4),repeat=3) if 0<sum(j*j for j in i)<=9]
    group=Counter('pair'+''.join(map(str,sorted(map(abs,k)))) for k in legs)
    assert len(group)==9 and sum(group.values())==122
    c={k:tuple(map(F,v)) for k,v in read('static_bridge/cert').items()}
    assert all(0<l<=u<l+F('1e-30') for l,u in c.values())
    assert len(c)==20 and set(group)|{'constant','Y','pair000','T0'}=={
             k for k in c if not k.startswith('H') and k not in ('T1','T2')}
    a=read('free_mean/account')
    cur=F(a['K00_lower'])
    six=F(a['six_zero_dynamic_upper'])
    q={k:m+9*sum(int(v)**2 for v in k[4:]) for k in group}
    p={k:c[k][0]/group[k] for k in group}
    lam=sum(c[k][0]/q[k]**2 for k in group)/(2+sum(group[k]/q[k]**2 for k in group))
    assert 0<lam<min(p.values())
    assert lam==sum(group[k]*(p[k]-lam)/(2*q[k]**2) for k in group)
    v={k:(p[k]-lam)/(4*q[k]**2) for k in group}
    worst=max(v,key=v.get)
    assert worst=='pair001'
    second=max(v[k] for k in group if k!=worst)
    base=F(read('paired_caps/table')['V'][1])
    z=F(read('paired_caps/narrow')['marginal_v2_norm'][0])
    n=group[worst]
    flow=second*base+(v[worst]-second)*n*z*z
    assert 0<flow<base*v[worst]
    gap=b*b+1/m+sum(group[k]/q[k] for k in group)-2*(m-1)
    err=sum((c[k][1]-c[k][0])/q[k] for k in group)
    s=F('.154485')
    assert s>F(read('burn_stein/transfer')['2']['s'])
    negative1=2*b*lam-c['Y'][0]
    negative2=lam-c['pair000'][0]
    assert negative1>0 and negative2>0
    # mean of Y may have either sign. pay the interval on its coefficient explicitly.
    assert c['Y'][1]<2*b*lam and c['pair000'][1]<lam
    movement=s*rt(negative1**2+4*negative2**2/m)+s*s*negative2
    control=c['constant'][0]-lam*gap-movement-flow-err
    net=(1-c['T0'][1]/F('.72'))*cur-six+control
    assert F('.72')>c['T0'][1] and control>0 and net>F('1.2e-6')
    return dict(number_of_nonconstant_orbits_paid=12,shells=dict(group),
                price_per_direction={k:out(w) for k,w in sorted(v.items())},
                multiplier=out(lam),excess_gaussian_power=out(gap),
                velocity_price=out(flow),zero_coordinate_debit=out(movement),
                Y_and_powers_lower=out(control,True),
                curvature_fraction_retained=out(1-c['T0'][1]/F('.72'),True),
                physical_partial_lower=out(net,True),
                unpaid='T_h outside the 12 nonconstant orbits and constant, plus dynamic terms other than J6',
                full_sign=None,gate_D=False,reopen=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
