"""One stationary three-mode readout, two predeclared auxiliary prices."""
import json,sys
from fractions import Fraction as F
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'paired_caps'))
import detect as old
assert old.here==here.parent/'paired_caps' and __debug__
read=old.read
def floor(x,d=24):
    return F((x*10**d)//1,10**d)
def get(source,arm,method):
    stat=read('b_support/certified')
    lo=F(stat['1'][source]['lower'])
    other=F(stat['1/4'][source]['lower'])
    rows=read('b_support/'+method)
    res={}
    for label,item in rows.items():
        a=F(item['a'])
        if arm=='single' and a!=1:continue
        t=(1-a)*4/3
        assert F(label)==a and 0<=t<=1
        gross=lo+t*(other-lo)
        val=gross-F(item['fee'])
        res[label]=old.dec(floor(val))
    choice=max(res,key=lambda j:F(res[j]))
    return dict(best=choice,net=res,mean=old.dec(floor(old.h*F(res[choice]))))
def aggregate(method):
    t=read('paired_caps/table')
    comp={}
    for source in ('archive','current'):
        for arm in ('single','joint'):
            for f in dict.fromkeys(['fees','joint_fees',method]):
                comp[source+'_'+arm+'_'+f]=get(source,arm,f)
    key='current_joint_'+method
    a=F(comp[key]['mean'])
    b=F(read('b_noise/combined')['M2'])
    assert a>F(t['B_witness']['mean_lower']) and 0<b<F(t['B_witness_M2'])
    z=a*a/b
    kl=2*(z+z**2/3+z**3/5)
    lower=floor(kl)
    u=t['camera_KL_nats']['B']
    assert F(u['I_0_ss'][0])<lower<F(u['I_0_ss'][1])
    u['I_0_ss'][0]=old.dec(lower)
    for k,part in [('initial_0_ss_minus_0_start','I_0_start'),('direct_0_ss_minus_h_start','I_h_start')]:
        u[k][0]=old.dec(lower-F(u[part][1]))
    t['B_witness_M2']=old.dec(b)
    t['B_witness']=old.r.witness(a,b)
    t['record_B']=old.record(a,b)
    t['rate']['B']['stationary_KL_liminf_lower']=t['record_B']['KL_liminf']
    t['contrast_log_A_minus_twice_log_B']['I_0_ss']=old.contrast(*(t['camera_KL_nats'][j]['I_0_ss'] for j in 'AB'))
    for k in ('conditional_failure_upper','conditional_failure_including_comparisons'):
        t[k]=old.dec(F(t[k])+F('.000628633'))
    t['B_single_statistic']={}
    for arm in ('single','joint'):
        c=comp['current_'+arm+'_'+method]
        x=F(c['mean'])**2/b
        t['B_single_statistic'][arm]=dict(alpha=c['best'],mean_lower=c['mean'],
               KL_lower=old.dec(floor(2*(x+x*x/3+x**3/5))),additional_risk='0' if arm=='single' else '.000628633')
    t['B_comparison']=comp
    t['B_method']=method
    assert not any(t[k] for k in ('gate_D','reopen','confirmation','new_physical_draws'))
    return t
def forward_probability(windows):
    from test_statistic import observed
    from math import asinh,sqrt,fsum,isfinite,exp
    r=read('b_support/latest')['record_B']
    c=sqrt(float(F(r['asinh_coefficient_squared'])))
    L=float(r['eta'])*fsum(asinh(c*observed(x,'B','I_0_ss')) for x in windows)
    if not isfinite(L):raise ValueError(L)
    y=exp(-2*abs(L))
    return (1 if L>=0 else y)/(1+y)
if __name__=='__main__':
    print(json.dumps(aggregate(sys.argv[1] if len(sys.argv)>1 else 'motion_fees'),indent=1))
