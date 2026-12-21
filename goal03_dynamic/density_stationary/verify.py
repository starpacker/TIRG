"""Recompute the tight price and a looser one with a different current certificate."""
import json,sys
from decimal import Decimal as D,getcontext
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_shared_cam'))
import paired
getcontext().prec=62
def raw(k):return json.loads((here.parent/(k+'.json')).read_bytes(),parse_float=D)
def looser():
    def mat(k,*keys):
        x=raw(k)
        for t in keys:x=x[t]
        return x['matrix']
    arrays=[mat('density_ou_guard/matrix','circular'),mat('density_lag_oneguard/cert'),
          mat('density_pair_guard/checked'),mat('density_round_three/checked','protected')]
    rows=[['11.655','499.37','4.290','.010192'],['.628','27.14','.095','.002586'],['17.404','735.07','3.655','.005092']]
    q=T=G=D(0)
    for j,(n,K,t) in enumerate(zip([6,24,12],[9,45,18],['(0, 0, 1)','(0, 1, 2)','(0, 1, 1)'])):
        a,b,c,g=map(D,rows[j])
        for i,x in enumerate([a,b,c]):assert sum(D(m[j][i])for m in arrays)<x
        assert D(raw('density_multiplier_t/inputs')['moments'][t]['2'])<g
        q+=a*a*(K+D('2.974'))**2/(4*n*K)
        T+=(a*a+D('.426')*b*b)/n
        G+=g*a+D('.426')*c
    assert q<245 and D('.079')*T.sqrt()/2<D('7.60') and G/2<D('1.82')
    x=raw('density_ou_static/checked')
    caps=list(map(F,['.281','.635','.967','.204','.243']))
    assert all(F(v)<c for v,c in zip(x['negative'],caps))
    params=[100000000,0,0,0,0,-20229527,-6763115,5454883]
    z,info=paired.evaluate(245,params,caps)
    r=F(info['R1'])/paired.p
    assert r<F('1.684')
    e=raw('density_exact_end/bounded')
    assert D(e['center'][0])-D(x['center_loss'])>D('38.74')
    assert D(e['low_fee'])+D(x['fee'])<D('.001')
    extra=sum(D(raw(k)[s])for k,s in [('density_time_guard/rational','bound'),('density_time_guard/inputs','total'),
                          ('density_pair_guard/direct','total'),('density_pair_guard/terminal','total')])
    # These four terms had a 1.458 camera bound. Charge every term 8% more.
    assert F('1.08')**2*F('1.458')>r and D('1.08')*extra<D('.34')
    rem=F('38.74')-F('7.60')-F('1.82')-F('.001')-F('.34')-z
    assert rem>3
    print('alternative current price',float(z),'alternative lower',float(rem))
def checks():
    d=raw('density_stationary/checked')
    L,U=map(D,d['micro'])
    m=D('.004')**2*L/10**6
    assert D(d['mean'][0])<=m and L>D('6.49') and U<71
    a,b=[list(map(D,d['camera_KL_nats'][k]['I_0_ss']))for k in 'AB']
    assert 0<D('5.31e-15')<a[0]<=2*m*m/D(raw('density_odd_kl/checked')['M2'])
    r,s=map(D,d['ss_contrast']['R'])
    assert r<=(a[0]/b[1]**2).ln() and s>=(a[1]/b[0]**2).ln()
    w=(a[1]/a[0]*(b[1]/b[0])**2).ln()
    assert 0<=D(d['ss_contrast']['width_upper'])-w<D('1e-13')
    assert d['new_draws']==0 and not any(d[k]for k in ['reopen','gate_D','confirmation'])
    from assemble import value
    assert value()==d
    print('stationary',L,U,'KL lower',a[0],'width',w)
if __name__=='__main__':
    assert __debug__
    looser()
    checks()
