"""Independent arithmetic for a single stationary camera record. No data access."""
from fractions import Fraction as F
from functools import cache
from math import ceil,factorial,isqrt
from pathlib import Path
import json
assert __debug__
here=Path(__file__).resolve().parent
read=lambda f:json.loads((here.parent/(f+'.json')).read_bytes())
tab=read('joint/table')
detect=read('detect/restarts')['B']['I_0_ss']
a=F('0.000001329436915')
b=F(tab['B_witness_M2'])
assert a==F(detect['mean_lower']) and b==F(detect['second_upper'])
m=a*a/b
V=F(tab['V'][1])
h=F(1,250)
assert 0<m<1
goal=F(1,5)
guard=F(1,10**6)
warm=12
pad=4000
def down(x,n=36):return F(x*10**n//1,10**n)
def above(x,n=36):return -down(-x,n)
def dec(x,n=24,upper=False):
    k=ceil(x*10**n) if upper else x*10**n//1
    return ('-' if k<0 else '')+str(abs(k)//10**n)+'.'+str(abs(k)%10**n).zfill(n)
@cache
def negsmall(x):
    assert F(1,2)<=x<=1
    # -log(x) = sum_{j>=1} (1-x)^j/j, positive tail.
    t=1-x
    n=148 if t>F(1,10000) else 14
    v=sum(t**j/j for j in range(1,n+1))
    return down(v),above(v+t**(n+1)/((n+1)*x))
@cache
def neglog(x):
    x=F(x)
    if x>1:
        v,w=neglog(1/x)
        return -w,-v
    assert x>0
    k=0
    while x<F(1,2):
        x*=2
        k+=1
    return tuple(y+k*b for y,b in zip(negsmall(x),negsmall(F(1,2))))
@cache
def ex(x):
    # Direct negative exponential at x/64, then raise the interval to 64.
    x=F(x)
    assert 0<=x<64
    y=-x/64
    ll=sum(y**k/factorial(k) for k in range(39))
    low=ll+y**39/factorial(39)
    assert low>0
    return down(down(low,43)**64),above(above(ll,43)**64)
def upper_cost(r,C,ticks):
    y=ex(r*h*ticks)[1]
    return C*y/(1-y)
def sufficient(u,v,delta):
    # [u,v] is a certified bracket on the per-block exponent.
    x,y=neglog(2*delta)
    n=ceil(y/u)
    assert (n-1)*v<x<=y<=n*u
    return n,ex(n*u)[1]/2
def mix(r,price):
    x=upper_cost(r,price,warm+pad)
    assert x<2*guard**2
    return x
def stream():
    receipt=read('record/stream')
    low=receipt['continuous_stationary_necessary_both']
    x,y=neglog(F(2,5))
    k=F(low['time_strictly_above'])*V/2
    assert x>k/2 and (x-k/2)**2>k
    t=F(low['grid_time'])
    assert low['ticks']==200 and low['frames']==201 and t==200*h
    assert 199*h<F(low['time_strictly_above'])<t
    assert (y-t*V/4)**2<t*V/2
    assert F(low['Chernoff_per_time_ub'])>=V/4
    base=read('mix/cost')['cases']
    boost=read('mix/boost')
    vals={}
    for tag,r,C,G in [('base',F('1.998'),base['center']['C'],base['gibbs_pair']['C']),
                      ('boost',F(boost['drift']['rate']),boost['prices']['center'],boost['prices']['gibbs_pair'])]:
        vals[tag]={}
        for key,s in receipt[tag].items():
            n,k=s['n'],s['gap_ticks']
            if key=='product_llr':
                assert n%2 and n*m<=1-m
                j=n
            else:
                assert key=='asinh' and n%2==0
                j=n//2
            u=j*neglog(1-m)[0]
            q=F(s['product_risk_ub'])
            p=goal-guard
            assert ex(u)[1]/2<=q<p
            binary=p*neglog(q/p)[0]+(1-p)*neglog((1-q)/(1-p))[0]
            cost=(n-1)*upper_cost(r,F(C),k)
            assert cost<=F(s['dependence_ub'])<F(s['binary_KL_lb'])<=binary
            assert mix(r,F(G))<=F(s['Gibbs_KL_ub'])
            ticks=(n-1)*(4+k)+4
            assert F(s['gap'])==k*h and s['stationary_frames']==ticks+1 and F(s['stationary_time'])==ticks*h
            assert s['Gibbs_frames']==ticks+2*pad+1
            assert F(s['Gibbs_time_with_preparation'])==(ticks+2*pad+warm)*h
            vals[tag][key]=dict(time=s['stationary_time'],margin_lb=dec(binary-cost))
    return vals

def old_rate():
    d=read('record/rate')
    alpha,W=F('1.368'),F('1.215')
    k=1/(1+2*alpha)
    t=F(138,250)
    e=1-1/W
    assert F(d['gap'])==t and F(d['period'])==t+4*h and F(d['alpha'])==alpha and F(d['cap'])==W
    assert k==F(d['kappa']) and k*a/b==F(d['slope']) and e-alpha*e*e>=k/2
    # 2k times the scalar majorant, after pulling out x:
    # (2+x)(1+2 alpha x)^2 - 2k(1+2 alpha+2 alpha x).
    assert 2==2*k*(1+2*alpha) and 1+8*alpha-4*alpha*k>0
    lo,hi=ex(t)
    rho=F(d['rho_ub'])
    assert F(1,3)<lo<hi<=rho<1
    z=(1-rho)/(1+rho)
    assert z>=F(d['z_lb'])>0
    ratio=W**2*k**2*m/(W-1)**2
    eps=F(d['eps_ub'])
    assert 0<ratio<1 and neglog(eps/(W-1))[1]<=z*neglog(ratio)[0]
    lam=1-k*m/2
    assert lam==F(d['lambda_exact'])<=F(d['lam_ub'])
    slack=lam-rho-eps-rho/alpha
    assert slack>=F(d['spectral_slack_lb'])>0
    u,v=neglog(lam)
    n,r=sufficient(u,v,goal)
    j,w=sufficient(u,v,goal-guard)
    assert r<=F(d['risk_ub']) and w+guard<=goal
    assert n==d['n'] and j==d['n_with_padding']
    period=t+4*h
    assert n*period-t==F(d['time_ub'])==(d['frames']-1)*h
    assert j*period-t+(warm+2*pad)*h==F(d['Gibbs_time_ub'])
    assert F(d['Chernoff_per_time_lb'])<=u/period
    assert F(d['KL_per_time_lb'])<=2*u/period and V<=F(d['KL_per_time_ub'])
    return dict(stationary_n=n,Gibbs_n=j,stationary_time=d['time_ub'],
                slack_lb=dec(slack),risk_upper=dec(r,24,True),KL_rate_lb=dec(2*u/period))

def eta_gap(ticks):
    a,b=ex(h*ticks)
    return (1-b)/(1+b),(1-a)/(1+a)
def simple_rate():
    k=114
    gap=h*k
    period=gap+4*h
    # tanh(g/2)/(g+l) is stationary when sinh g = g+l.
    assert 1/ex(gap)[0]-ex(gap)[0]<2*period
    assert 1/ex(gap+h)[1]-ex(gap+h)[1]>2*(period+h)
    lo,hi=eta_gap(k)
    eta=down(lo,24)
    assert eta/period>eta_gap(k+1)[1]/(period+h)
    x,y=neglog(1-m)
    u,v=eta*x/2,hi*y/2
    n,r=sufficient(u,v,goal)
    j,w=sufficient(u,v,goal-guard)
    boot=read('mix/boost')
    extra=mix(F(boot['drift']['rate']),F(boot['prices']['gibbs_pair']))
    assert w+guard<=goal and r<=goal
    # An optional direct-cost Gibbs design, using the remaining error margin.
    n2,pad2=128730156,4315
    charge=upper_cost(F(boot['drift']['rate']),F(boot['prices']['gibbs_pair']),warm+pad2)
    tv=F(isqrt(ceil(charge*10**60/2)-1)+1,10**30)
    error=ex(n2*u)[1]/2+tv
    assert tv**2>=charge/2 and error<goal
    direct=dict(n=n2,pad_each=pad2,frames=(k+4)*n2-k+2*pad2+1,
                time=dec(n2*period-gap+(2*pad2+warm)*h,3),TV_upper=dec(tv,24,True),
                risk_upper=dec(error,24,True))
    kl=2*(m+m*m/3+m**3/5)
    return dict(gap_ticks=k,gap=dec(gap,3),period=dec(period,3),exponent_multiplier_lower=dec(eta),
                c_square=str(a*a/(b*(b-a*a))),m=str(m),rate_per_block_lb=dec(u),
                n=n,frames=(k+4)*n-k+1,time=dec(n*period-gap,3),risk_upper=dec(r,24,True),
                n_with_padding=j,Gibbs_frames=(k+4)*j-k+2*pad+1,
                Gibbs_time=dec(j*period-gap+(2*pad+warm)*h,3),
                Gibbs_risk_upper=dec(w+guard,24,True),Gibbs_KL_ub=dec(extra,24,True),Gibbs_direct=direct,
                Chernoff_per_time_lb=dec(u/period),KL_via_affinity_lb=dec(2*u/period),
                KL_via_variation_lb=dec(kl*eta/period),KL_upper_per_time=dec(V,24,True))
def run():
    return dict(simple=simple_rate(),spectral=old_rate(),stream=stream())
if __name__=='__main__':print(json.dumps(run(),indent=2))
