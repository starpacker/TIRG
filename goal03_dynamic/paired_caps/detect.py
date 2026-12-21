"""Propagate certified changes only. The B five-frame statistic remains fixed."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/k) for k in ('record','detect','rates')]
from stream import expminus,read,json,h,warm,ceil,F,lo,hi,dec,log,delta
import restarts as r
from table import contrast
assert __debug__
def record(a,b):
    m=a*a/b
    c=a*a/(b*(b-a*a))
    g=114*h
    period=g+4*h
    d=expminus(g)
    eta=F(d*10**24//(2+d),10**24)
    rate=-eta*log(1-m)[1]/2
    n=ceil(-log(2*delta)[0]/rate)
    risk=lambda j:1/(2*(1+expminus(rate*j)))
    assert risk(n)<delta and risk(n-1)>delta
    boost=read('mix/boost')
    j=n+3
    pad=4400
    charge=F(boost['prices']['gibbs_pair'])/expminus(F(boost['drift']['rate'])*h*(warm+pad))
    assert risk(j)<delta and charge<2*(delta-risk(j))**2
    kl=2*(m+m*m/3+m**3/5)
    return dict(eta=dec(eta),asinh_coefficient_squared=str(c),n=n,period=dec(period),stationary_time=dec(period*n-g),
        Gibbs_time=dec(period*j-g+h*(warm+2*pad)),Gibbs_n=j,pad=pad,
        risk_upper=hi(risk(n)),KL_liminf=lo(kl*eta/period),Chernoff_liminf=lo(rate/period))
def table():
    d=read('diagonal_force/table')
    new=read('paired_caps/checked')
    w=read('paired_caps/narrow')
    a,b=F(w['mean_lower']),F(w['M2'])
    assert b<F(d['B_witness_M2']) and a==F('1.329436915e-6')
    d['B_witness_M2']=w['M2']
    lower=2*a*a/b
    d['B_witness']=r.witness(a,b)
    d['record_B']=record(a,b)
    d['rate']['B']['stationary_KL_liminf_lower']=d['record_B']['KL_liminf']
    d['necessary']={}
    for k,v in d['camera_KL_nats'].items():
        u=new[k]
        l=F(int(lower*10**24),10**24) if k=='B' else F()
        h0=F(u['five_upper'])
        x,y=map(F,v['I_0_ss'])
        assert x<=l<h0<y
        v['I_0_ss']=[dec(l),dec(h0)]
        d['path_fraction_upper'][k]=hi(h0/F(d['whole_path_KL'][0]))
        for key,law in [('initial_0_ss_minus_0_start','I_0_start'),('direct_0_ss_minus_h_start','I_h_start')]:
            p,q=map(F,v[law])
            v[key]=[dec(l-q),dec(h0-p)]
        d['rate'][k].update(stationary_KL_per_T_upper=u['rate_upper'],whole_minus_visible_per_T_lower=u['gap_lower'],
                              fraction_upper=dec(1-F(u['fraction_lower'])))
        # Binary data processing at risk .2 for every symmetric experiment.
        required=(1-2*delta)*log((1-delta)/delta)[0]
        n=ceil(required/F(u['rate_upper'])/h)
        d['necessary'][k]=dict(restarts=r.lower(h0),ticks=n,time=dec(n*h))
    d['contrast_log_A_minus_twice_log_B']['I_0_ss']=contrast(*(d['camera_KL_nats'][i]['I_0_ss'] for i in 'AB'))
    d['six_zero_sector_only']=read('face_lag/local')['full']['sector_upper']
    d['K00_lower']=read('power_tail/checked')['K00_lower']
    # A different, whole-observable Hodge trial. Do not add its price to J6.
    w=d['A_witness']
    x=F(read('energy/trial')['x'][1])
    assert x<1 and F('1.082327')**2>=F(d['V'][1])
    tau=F(read('local_residual/paired')['norm_upper'])
    floor=F(w['static_floor'])+(1-x/2)*(F(d['K00_lower'])-F('5.4e-6'))
    w.update(static_floor=lo(floor),centered_L2_multiplier=dec(tau/2),
             direct_L2_sufficient=lo(floor/F('1.082327')),
             conditional_L2_if_center_nonnegative=lo(2*floor/tau))
    assert not any(d[s] for s in ['gate_D','reopen','new_physical_draws','confirmation'])
    return d
def forward_probability(windows):
    from test_statistic import observed
    from math import asinh,exp,sqrt,fsum,isfinite
    t=read('paired_caps/table')['record_B']
    c=sqrt(float(F(t['asinh_coefficient_squared'])))
    s=float(t['eta'])*fsum(asinh(c*observed(x,'B','I_0_ss')) for x in windows)
    if not isfinite(s):raise ValueError(s)
    y=exp(-2*abs(s))
    return (1 if s>=0 else y)/(1+y)
if __name__=='__main__':print(json.dumps(table(),indent=2))
