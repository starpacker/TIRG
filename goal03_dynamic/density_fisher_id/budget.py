"""Stationary signal variances and forward hidden likelihood Fisher envelope."""
from fractions import Fraction as F
from math import isqrt,ceil,factorial
from pathlib import Path
import json
p=Path(__file__).resolve().parent
def get(name):return json.loads((p.parent/(name+'.json')).read_bytes())
def root(x):
    t=isqrt(int(x*10**64))
    return F(t+1,10**32)
def fmt(x,up=True):
    n=ceil(x*10**20)if up else int(x*10**20)
    assert n>=0
    return f'{n//10**20}.{n%10**20:020d}'
def dif(t):
    return sum((-1)**(i+1)*(2*t)**i/factorial(i)for i in range(1,12))
def price(c):
    G=get('density_fisher_id/gradient')[c]
    S=get('density_fisher_id/squares')
    P=get('density_odd_center/center')
    curves=get('density_history_shell/joint')['norm']
    p2=2*sum(F(v['nonlinear']['mu2'])for v in P.values())
    err=F(curves['Z'])+F(curves['Q2'])+2*root(p2)
    visible=get('density_hist_static/visible')[c]
    out={}
    fees={}
    for d in ['plus','minus']:
        l=-F(S['lower'][c][d]['signed_second_upper'])
        u= F(S['upper'][c][d]['signed_second_upper'])
        m=F(visible[d]['lower'])**2 / F(visible['norm']['upper'])
        z=F() if d=='plus' else err
        x=(root(u-m)+z)**2
        fees[d]=x/4
        out[d]=dict(A2_lower=fmt(l,False),A2_upper=fmt(u),conditional_mean2_lower=fmt(m,False),
                    polynomial_variance_upper=fmt(u-m),extra_rms=fmt(z),V_upper=fmt(x),J_upper=fmt(x/4))
    g=F(G['plus']['upper'])
    rates=[]
    for j in range(1,17):
        t=F(j,1000)
        rates.append([str(t),fmt(min(fees['plus'],g*dif(t)/4))])
    row={'J_plus_time_upper':rates}
    for n in [256,4096]:
        h=F(16,n*1000)
        row['J_plus_average_'+str(n)]=fmt(sum(min(fees['plus'],g*dif(i*h)/4)for i in range(1,n+1))/n)
    return {**out,**row}
if __name__=='__main__':
    d={c:price(c)for c in 'AB'}
    print(json.dumps(d,indent=1))
    dest=p/'budget.json'
    if dest.exists():assert json.loads(dest.read_bytes())==d
    else:
        with dest.open('x')as f:json.dump(d,f,indent=1);f.write('\n')
