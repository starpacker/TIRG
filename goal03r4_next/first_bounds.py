"""Two-sided conditional accounting for the initial 03R.4 joint posterior proof."""
from pathlib import Path
import json,sys
from fractions import Fraction as F
from decimal import Decimal as D,getcontext
from mpmath import iv
import audit
iv.dps=50
getcontext().prec=58
base=Path(__file__).resolve().parent
old=base.parent/'goal03r3'
R=iv.mpf
def rr(x):return R(x.numerator)/x.denominator
def up(x,n=14):return F(int((x*10**n).b)+1,10**n)
def fmt(x):return str(D(x.numerator)/D(x.denominator))
def read(p):return json.loads(p.read_text('utf8'),parse_float=str)
def prices():
    u=read(old/'CERTIFICATE.json')
    y=read(base/'upper_a/price.json')
    j=read(base/'joint_fiber/price.json')
    x=u['certified_inputs']
    assert F(str(x['thermal_Z2_lower']))==F('1.2929168')
    w=y['integral'];p=y['propagation']
    a=(F('7.72')-F(w['total'],2**44))*61/F('.95')/2**24
    assert a/F('1.273')<=F(w['finite'])
    # Only pre-normalization WU price is affected. The tail is under pi.
    stat=a/F('1.2929168')+F(w['tail'])
    raw=stat+F(p['prep_price'])+F(p['barrier'])+F(x['A_mixture_dynamic_upper'])
    dv=up(rr(raw)/(1-iv.exp(-R('1.37'))),15)
    assert dv<F(y['Dv'])
    t={k:F(v) for k,v in j['components'].items()}
    assert t['mixture']==F('3.24')*F(y['Dv'])
    assert sum(t.values())==F(j['B_upper'])
    A=F('3.266')*dv+F(x['A_log_tail_upper'])
    new=F('3.24')*dv
    B=F(j['B_upper'])-t['mixture']+new
    B0=F(j['basic_B_upper'])-t['mixture']+new
    assert B0-B==F('4.58')*(F(u['without_extra_fifth_column_assumption']['B_drive_information_upper'])-F(x['B_drive_information_upper']))
    return dv,dict(A=A,B=B,B_no5=B0)
def qmax(j):
    l,h=F(0),F(1)
    for i in range(65):
        x=(l+h)/2
        if x/2+x*x/12+x*x*x/30>j:h=x
        else:l=x
    return h
def account(x,arm,L,U,js):
    # Odd trial on the same clipped statistic, transported to K210.
    P=x[arm+'_projection']
    mean=F(P['observable_mean_lower'])
    second=F(P['observable_second_upper'])
    trial=mean*mean/second
    q=qmax(js)
    rho=mean*F(str(P['clip']))/second
    assert rho<1
    e=q-trial
    assert 0<e
    # L1 transfer at each argument, including denominator perturbation.
    Jfloor=L-F('1.8e-16')
    Jcap=U+F('1.1e-19')
    de=3*(1+rho)**2*F('1.1e-72')
    return dict(I=[fmt(L),fmt(U)],J_transferred=[fmt(Jfloor),fmt(Jcap)],
            JS_upper=fmt(js),Q_upper=fmt(up(rr(q))),trial_sup_bound=fmt(up(rr(rho))),
            residual_upper=fmt(up(rr(e))),J_residual_upper=fmt(up(rr(e+de))))
def pair(x,dv,caps,no5=False):
    src=x['without_extra_fifth_column_assumption'] if no5 else x
    k=F((src if no5 else x['certified_inputs'])['B_drive_information_upper'])
    risk=F(src['failure_union_upper'] if no5 else x['discrete_failure_union_upper'])+F('.00045')
    c={}
    for arm in 'AB':
        low=F(x['conditional_population_intervals'][arm]['lower'])
        u=up(rr(caps['B_no5' if no5 and arm=='B' else arm]),13)
        js=F('.799')*dv+(k if arm=='B' else 0)
        c[arm]=account(x,arm,low,u,js)
    a,h=map(D,c['A']['I'])
    b,g=map(D,c['B']['I'])
    return dict(channels=c,failure_union_upper=fmt(risk),contrast=audit.contrast(a,b,h,g))
def receipt():
    assert __debug__
    x=read(old/'CERTIFICATE.json')
    dv,caps=prices()
    return dict(Dv_upper=fmt(dv),regular=pair(x,dv,caps),without_extra_fifth_column=pair(x,dv,caps,True),
                conditions='See JOINT.md and the source certificate. Original discrete startup movie only.',
                status='INCONCLUSIVE',reopen=False,confirmation_opened=False,physical_trajectories_added=0)
if __name__=='__main__':
    r=receipt()
    p=base/'first_bounds.json'
    if '--emit' in sys.argv:p.write_bytes((json.dumps(r,indent=2)+'\n').encode())
    else:assert read(p)==r
    print(r['Dv_upper'])
    for z in ('regular','without_extra_fifth_column'):
        w=r[z]
        print(z,w['failure_union_upper'],*[w['channels'][k]['I'] for k in 'AB'],w['contrast']['width'])
