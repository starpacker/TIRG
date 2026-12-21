"""One stationary movie sequence. Gaps and padding count toward the cost."""
from pathlib import Path
from math import ceil
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'detect'))
from restarts import F,lo,hi,dec,log,json,read
from check import power
h=F(1,250)
delta=F(1,5)
guard=F(1,10**6)
pad=4000
warm=12
def expminus(x):
    assert x>0
    s=F()
    for i in range(110,0,-1):
        s=(1+s)*x/i
    return s
def d_low(p,q):
    assert 0<q<p<1
    return p*log(p/q)[0]+(1-p)*log((1-p)/(1-q))[0]
def design(r,C,G,m,rule,n,k):
    p=delta-guard
    if rule=='product_llr':
        assert n%2 and n*m<=1-m
        q=power(1-m,n)[1]/2
    else:
        assert rule=='asinh' and n%2==0
        q=power(1-m,n//2)[1]/2
    q=F(hi(q))
    price=(n-1)*C/expminus(r*h*k)
    limit=d_low(p,q)
    assert F(hi(price))<F(lo(limit))
    extra=G/expminus(r*h*(warm+pad))
    assert extra<=2*guard**2
    length=4*n+k*(n-1)
    return dict(n=n,gap_ticks=k,gap=dec(k*h),product_risk_ub=hi(q),
                dependence_ub=hi(price),binary_KL_lb=lo(limit),
                stationary_frames=length+1,stationary_time=dec(h*length),
                Gibbs_KL_ub=hi(extra),Gibbs_frames=length+2*pad+1,
                Gibbs_time_with_preparation=dec(h*(length+2*pad+warm)))
def lower(V):
    # sqrt(k)+k/2 < log(1 / (2 delta)), k=V*t/2
    a,b=log(F(5,2))
    def excluded(t):
        k=t*V/2
        return k/2<a and k<(a-k/2)**2
    n=0
    while excluded(h*n):n+=1
    t=F('0.796507')
    assert excluded(t) and (n-1)*h<t<n*h
    k=n*h*V/2
    assert k>(b-k/2)**2
    return dict(time_strictly_above=dec(t),ticks=n,frames=n+1,grid_time=dec(h*n),
                Chernoff_per_time_ub=hi(V/4))
def run():
    tab=read('joint/table')
    t=read('detect/restarts')['B']['I_0_ss']
    m=F(t['mean_lower'])**2/F(t['second_upper'])
    assert t['second_upper']==tab['B_witness_M2'] and t['mean_lower']=='0.000001329436915'
    out=dict(continuous_stationary_necessary_both=lower(F(tab['V'][1])),
             risk=dec(delta),guard=dec(guard),padding_ticks_each_end=pad)
    x=read('mix/cost')
    y=read('mix/boost')
    for name,r,c,g,params in [
        ('base',F('1.998'),x['cases']['center']['C'],x['cases']['gibbs_pair']['C'],
          ((15632025,3056),(31190942,3150))),
        ('boost',F(y['drift']['rate']),y['prices']['center'],y['prices']['gibbs_pair'],
          ((15627649,2728),(31176620,2812)))]:
        out[name]={rule:design(r,F(c),F(g),m,rule,n,k)
                   for rule,(n,k) in zip(('product_llr','asinh'),params,strict=True)}
    out.update(gate_D=False,reopen=False)
    return out
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=2))
