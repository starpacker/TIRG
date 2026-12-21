"""Direct product inequality. Real test, stationary and continuously prepared designs."""
from stream import *
from math import exp,fsum,asinh,sqrt,isfinite
from test_statistic import observed
bref=read('detect/restarts')['B']['I_0_ss']
a,b=map(F,(bref['mean_lower'],bref['second_upper']))
m=a*a/b
steps=114
g=h*steps
period=g+4*h
d=expminus(g)
eta=F(d*10**24//(2+d),10**24)
c2=a*a/(b*(b-a*a))
kl=2*(m+m*m/3+m**3/5)
def compute():
    r=-eta*log(1-m)[1]/2
    n=ceil(-log(2*delta)[0]/r)
    def risk(j):return 1/(2*(1+expminus(r*j)))
    assert risk(n)<delta
    boot=read('mix/boost')
    j=128730156
    pad2=4315
    charge=F(boot['prices']['gibbs_pair'])/expminus(F(boot['drift']['rate'])*h*(warm+pad2))
    assert risk(j)<delta and charge<2*(delta-risk(j))**2
    # Independent Taylor check against the second program.
    alt=read('record_check/checked')['simple']
    assert F(alt['m'])==m and F(alt['c_square'])==c2
    assert alt['n']==n and F(alt['time'])==period*n-g
    assert F(alt['exponent_multiplier_lower'])==eta and F(alt['Gibbs_direct']['time'])==period*j-g+h*(warm+2*pad2)
    assert F(alt['KL_via_variation_lb'])<=kl*eta/period
    assert F(alt['Chernoff_per_time_lb'])<=r/period
    return dict(eta=dec(eta),period=dec(period),stationary_time=dec(period*n-g),
                Gibbs_time=dec(period*j-g+h*(warm+2*pad2)),n=n,Gibbs_n=j,
                stationary_risk_ub=hi(risk(n)),KL_per_time_lb=lo(kl*eta/period),
                Chernoff_per_time_lb=lo(r/period),reopen=False,gate_D=False)
def score(five):
    z=observed(five,'B','I_0_ss')
    if not isfinite(z):raise ValueError(z)
    return float(eta)*asinh(sqrt(float(c2))*z)
def forward_probability(windows):
    # Supply N gain-corrected five-by-three arrays, start times spaced by 118 frames.
    s=fsum(map(score,windows))
    t=exp(-2*abs(s))
    return (1 if s>=0 else t)/(1+t)
if __name__=='__main__':
    assert __debug__
    # Algebraic reversal check only.
    f=[[(1+r-2*j+1j*(j*r-2))/16 for j in range(3)] for r in range(5)]
    assert score(f) and abs(forward_probability([f])+forward_probability([f[::-1]])-1)<1e-14
    print(json.dumps(compute(),indent=2))
