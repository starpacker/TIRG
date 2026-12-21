"""Bound the stationary exponential test and the information rate with directed arithmetic."""
from stream import *
from math import exp,log as ln,fsum,tanh,isfinite
alpha=F('1.368')
kappa=1/(1+2*alpha)
cap=F('1.215')
gap_ticks=138
gap=gap_ticks*h
period=gap+4*h
prior=read('detect/restarts')['B']['I_0_ss']
a,b=F(prior['mean_lower']),F(prior['second_upper'])
m=a*a/b
c=a*kappa/b
lam=1-m*kappa/2

def sufficient(target):
    x,y=log(2*target)
    n=ceil(x/log(lam)[1])
    assert power(lam,n)[1]<=2*target<power(lam,n-1)[0]
    return n
def run():
    rho=F(hi(1/(1+expminus(gap))))
    z=(1-rho)/(1+rho)
    # L^r norm of w-1 via a rational upper bound on the logarithm.
    e0=1-1/cap
    assert e0-alpha*e0**2>=kappa/2
    var0=cap**2*kappa**2*m
    d=var0/(cap-1)**2
    assert 0<z<F(1,2) and 0<d<1
    x=-log(d)[1]*z
    eps=F(hi((cap-1)/(1+expminus(x))))
    assert rho<1 and lam>rho+eps+rho/alpha
    n=sufficient(delta)
    k=sufficient(delta-guard)
    V=F(read('joint/table')['V'][1])
    extra=F(read('mix/boost')['prices']['gibbs_pair'])/expminus(F('2.25')*h*(warm+pad))
    assert extra<=2*guard**2
    return dict(gap=dec(gap),period=dec(period),cap=dec(cap),alpha=dec(alpha),
                kappa=str(kappa),slope=str(c),rho_ub=hi(rho),z_lb=lo(z),
                eps_ub=hi(eps),spectral_slack_lb=lo(lam-rho-eps-rho/alpha),
                lam_ub=hi(lam),lambda_exact=str(lam),n=n,frames=(gap_ticks+4)*n-gap_ticks+1,
                time_ub=dec(n*period-gap),risk_ub=hi(power(lam,n)[1]/2),
                n_with_padding=k,Gibbs_time_ub=dec(k*period-gap+h*(2*pad+warm)),
                Chernoff_per_time_lb=lo(-log(lam)[1]/period),
                KL_per_time_lb=lo(-2*log(lam)[1]/period),KL_per_time_ub=hi(V),
                gate_D=False,reopen=False)
def score(o):
    """Bounded odd real score evaluated by bisection. Use gain-corrected B observable."""
    if not isfinite(o):raise ValueError(o)
    y=float(c)*abs(o)
    if not y:return 0.
    left,right=0.,ln(float(cap))
    from math import sinh
    for _ in range(60):
        t=(left+right)/2
        x=2*sinh(t/2)**2
        if sinh(t)*(1+2*float(alpha)*x)<y:left=t
        else:right=t
    return (1 if o>0 else -1)*(left+right)/2
def forward_probability(values):
    # Feed ordered scalar outputs from detect/test_statistic.observed(...,'B','I_0_ss').
    t=fsum(map(score,values))
    q=exp(-2*abs(t))
    return (1 if t>=0 else q)/(1+q)
def probe():
    for v in (0.,.01,.7,1.,5.,17.,50.,200.,1e6):
        assert score(-v)==-score(v)
        for t in (v,-v):
            w=exp(-score(t))
            s=float(c)*t
            assert w-1+float(alpha)*(w-1)**2<= -s+s*s/(2*float(kappa))+1e-14
    assert abs(forward_probability([.1,-.2])+forward_probability([.2,-.1])-1)<1e-15
if __name__=='__main__':
    assert __debug__
    probe()
    print(json.dumps(run(),indent=2))
