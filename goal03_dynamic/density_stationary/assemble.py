"""Exact combination of conditional stationary estimates. All KL units are nats for a single five-frame movie."""
from pathlib import Path
import json,sys
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import isqrt,ceil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_joint_current'))
from joint_price import price,camera
getcontext().prec=76
def readfile(s):return json.loads((here.parent/(s+'.json')).read_bytes(),parse_float=F)
def rt(x):
    y=F(x)*10**80
    k=isqrt(y.numerator//y.denominator)
    return F(k+int(k*k<y),10**40)
def dec(t,d=24,lo=False):
    w=-1 if lo else 1
    n=w*ceil(w*10**d*t)
    return ('-'if n<0 else '')+str(abs(n)//10**d)+'.'+str(abs(n)%10**d).zfill(d)
def ratio(a,b):
    def ln(t):
        assert t>0
        return F((D(t.numerator)/D(t.denominator)).ln())
    L,U=ln(a[0])-2*ln(b[1]),ln(a[1])-2*ln(b[0])
    dx=F(1,10**65)
    return dict(R=[dec(L-dx,14,True),dec(U+dx,14)],width_upper=dec(U-L+2*dx,14),
                terms=[dec(ln(a[1]/a[0])+dx,14),dec(2*ln(b[1]/b[0])+dx,14)])
def value():
    p=readfile('density_pair_guard/checked')
    assert not p['trial']
    parts={'OU':readfile('density_ou_guard/matrix')['circular'],'A1':readfile('density_lag_oneguard/cert'),
           'A2':p,'A3':readfile('density_round_three/checked')['protected']}
    v=readfile('density_multiplier_t/inputs')
    sig=F('.425192');tau=F('.078723')
    assert F(readfile('density_mark_center/camera_checked')['sigma'])<=sig
    assert F(readfile('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])+sig*rt(F(v['variance']))<=tau**2
    assert camera()<F('1.457537')
    q=V=Z=F()
    rows={}
    for j,(i,K,n,key) in enumerate([('a',9,6,'(0, 0, 1)'),('c',45,24,'(0, 1, 2)'),('d',18,12,'(0, 1, 1)')]):
        A,T,G=[sum(F(x['matrix'][j][k]) for x in parts.values())for k in range(3)]
        g=F(v['moments'][key]['2'])
        rows[i]=list(map(dec,[A,T,G,g]))
        q+=A**2*(K+F('2.974'))**2/(4*K*n)
        V+=(A**2+sig*T**2)/n
        Z+=g*A+sig*G
    end=readfile('density_exact_end/bounded')
    alt=readfile('density_ou_static/checked')
    negative=list(map(F,alt['negative']))
    L,U=map(F,readfile('density_ou_static/projected')['center'])
    assert -L<=F(alt['center_loss']) and L<=U<0
    c,d=map(F,end['center'])
    shared,receipt=price(q,negative)
    fees=dict(shared=shared,velocity=tau*rt(V)/2,explicit=Z/2,low=F(end['low_fee'])+F(alt['fee']),
              time=F(readfile('density_time_guard/rational')['bound']),
              pre=F(readfile('density_time_guard/inputs')['total']),
              pair_D3=F(readfile('density_pair_guard/direct')['total']),
              pair_D4=F(readfile('density_pair_guard/terminal')['total']))
    R=sum(fees.values())
    b=F(dec(c+L-R,12,True))
    B=F(dec(d+U+R,12))
    assert b>0
    mean=b*F('1.6e-11')
    mass=F(readfile('density_odd_kl/checked')['M2'])
    KL=F(dec(2*mean**2/mass,30,True))
    old=readfile('b_support/latest')
    cam=old['camera_KL_nats']
    a=[KL,F(cam['A']['I_0_ss'][1])]
    y=list(map(F,cam['B']['I_0_ss']))
    data={t:{k:list(map(F,cam[t][k])) for k in ('I_h_start','I_0_start','I_0_ss')} for t in 'AB'}
    data['A']['I_0_ss']=a
    for t,x in data.items():
        for k,f,g in [('step','I_0_start','I_h_start'),('initial','I_0_ss','I_0_start'),('direct','I_0_ss','I_h_start')]:
            x[k]=[x[f][0]-x[g][1],x[f][1]-x[g][0]]
        for k,v0 in x.items():x[k]=[dec(v0[0],30,True),dec(v0[1],30)]
    return dict(scope='finite 3D box, continuous stationary, g=.02, five-frame camera',
            status='INCONCLUSIVE',assumptions='conditional numerical envelopes, see REPORT.md and upstream proofs',
            q=dec(q),components=rows,negative=alt['negative'],joint=receipt,fees={k:dec(x) for k,x in fees.items()},
            center=[dec(c+L,20,True),dec(d+U,20)],radius=dec(R),micro=[dec(b,12,True),dec(B,12)],
            mean=[dec(mean,26,True),dec(B*F('1.6e-11'),26)],second=dec(mass,28),
            stationary_KL_A_lower=dec(KL,30,True),camera_KL_nats=data,ss_contrast=ratio(a,y),
            startup_contrast=old['contrast_log_A_minus_twice_log_B']['I_h_start'],
            conditional_failure_including_comparisons=dec(F(old['conditional_failure_including_comparisons']),14),
            new_draws=0,confirmation=False,reopen=False,gate_D=False)
if __name__=='__main__':print(json.dumps(value(),indent=1))
