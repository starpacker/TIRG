"""Joint translated derivative bound and one price for the reverse mark."""
from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_multiply'))
import price as h
from price import F,sqrt,up,json,xi
from math import factorial,comb
from collections import Counter
def read(z):return json.loads((home.parent/(z+'.json')).read_bytes())
def trial():
    bins=Counter()
    for k in range(1,5):
        f={idx:x for idx,x in h.u.items() if idx[-1]==k}
        bins[k]=h.r.prod(f,f)
    assert sum(bins.values())==h.U0
    bins[0]=F(1)
    parts=Counter()
    for k,norm in bins.items():
        for a in range(min(k,2)+1):
            t=k+2-2*a
            parts[t]+=comb(k,a)*comb(2,a)*factorial(a)*sqrt(F(factorial(t),2*factorial(k))*norm)
    q=sum(v**2 for v in parts.values())
    vel=F(read('density_current/verified')['weighted_U'])
    return sqrt(vel*q)+sqrt(max(xi.values())*h.Ug)
def compute():
    W=read('density_current/gram')
    w=F(W['w'])
    assert F(W['arm'])==1
    delta=F(read('density_current/form')['B_upper'])/2-h.b
    assert delta>0
    R=F(144)
    C=F('1.02')
    s=h.limits(R,C)
    t=trial()
    def option(alpha):
        M=h.residual_bound(alpha,delta,R,C,s)
        return (sqrt(2*M/w)+alpha*t)**2,alpha,M
    value,alpha,M=min(option(F(i,200))for i in range(201))
    raw=read('density_multiplier_t/checked')
    units=list(map(F,raw['units'][0]))
    dual=sum(a*a/(n*xi[k])for a,n,k in zip(units,[6,24,12],[9,45,18]))
    new=sqrt(dual*value)
    ball=F(raw['result']['T_ball'])
    center=F(raw['result']['T_center'])
    return dict(delta=up(delta),trial_norm=up(t),alpha=str(alpha),quadratic=up(M),
        joint_weighted=up(value),dual=up(dual),joint_charge=up(new),
        ball=up(ball),center=up(center),history=up(new+ball+center))
if __name__=='__main__':print(json.dumps(compute(),indent=1))
