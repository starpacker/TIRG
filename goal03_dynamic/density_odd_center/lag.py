"""Control the actual stationary three-frame conditional odd velocity. Exact prices."""
from fractions import Fraction as F
from math import ceil,prod,isqrt,factorial
from pathlib import Path
import json,sys
base=Path(__file__).resolve().parent
def load(x):return json.loads((base.parent/(x+'.json')).read_bytes())
def up(x):
    b=10**23
    z=ceil(x*b)
    assert z>=0
    return f'{z//b}.{z%b:023d}'
def ur(x,m=2):
    b=10**29
    y=int(x*b**m)
    if m==2:k=isqrt(y)
    else:
        k=1<<((y.bit_length()+m-1)//m)
        while True:
            j=((m-1)*k+y//k**(m-1))//m
            if j>=k:break
            k=j
    assert k**m<=y<(k+1)**m
    return F(k+(k**m<x*b**m),b)
h=F(1,250)
sig=F(load('density_prefix/tail')['sigma'])
Q=F(load('density_hodge_product/checked')['Q'])
tau=min(ur(F(load('density_prefix/tail')['tau2'])),Q+F(load('density_hodge_second/checked')['P']['L2']))
grad=load('density_gradient_cost/checked')
def total4(d):
    return ur(2*sum(F(t)**2 for t in d))
def derivative_moments():
    return {m:(2*sum(ur(F(b['G']['moments'][str(2*m)]),m)for b in grad.values()))**m for m in range(2,33)}
def tail(L,mom):
    def pos(i):
        return min(F(i**i*(m-i)**(m-i),m**m)*y/L**(m-i)for m,y in mom.items()if m>=i)
    return ur(pos(2)+sig*ur(pos(4)))
def cuts(L):
    t=F(97,100)/max(L)
    M=F(up(prod(1/(1-a*t)for a in L)))
    for b in range(15,70):
        def pos(i):
            return M*(i/t)**i/sum(F((b+i)**j,factorial(j))for j in range(120))
        yield b/t,ur(pos(2)+sig*ur(pos(4)))
def regular():
    fld=load('density_hodge_second/first')
    U=load('density_prefix_joint/checked')
    m=F(load('density_prefix/flux')['mean']);d=F(load('density_prefix/tail')['delta'])
    fourth=ur(d+2*m*F(U['energy_mean'])-m*m,4)
    g4=F(fld['C']['L4'])+fourth
    p4=F(load('density_hodge_second/checked')['P']['L4'])
    grad4={n:total4([z[n]['L4']for z in grad.values()])for n in ['G','P']}
    return h/2*(g4*grad4['P']+p4*grad4['G'])
def main(choice):
    data=load('density_odd_center/signed'+choice)
    M=load('density_odd_center/lag'+choice)
    assert data['w']==M['w']==choice
    dag=load('density_odd_motion/checked')
    motion=F(dag['full']['total'])
    cen=F(data['rms'])
    # W=projected explicit difference minus the removed linear gradient.
    a=load('density_history_filter/moments')
    wd=sum(ur(2*sum(F(v['norm4_squared'])for v in row.values()))for row in a.values())/2
    assert len(a)==2
    wp=ur(2*sum(F(v['four_sq'])for v in load('density_odd_center/center').values()))
    wc=total4([abs(F(z['c']))*ur((2+sig*ur(F(20)))/(F(k)+F('2.974'))**2,4)
              for k,z in data['rows'].items()])
    W4=wd+wp+wc
    assert W4<3
    # Fixed-factor error from replacing each time-averaged diagonal multiplier.
    mass=F(load('density_prefix/flux')['mean'])+F(load('density_hodge_second/checked')['P']['gaussian2'])
    pad=F(1,10**13)
    assert pad**2>(1+sig*81)*2*mass*F(2,10**16)**2
    explicit=regular()
    r0=cen+motion+explicit+pad
    sm=list(cuts(list(map(F,M['L'].values()))))
    gm=derivative_moments()
    sg=[(F(i*i),tail(F(i*i),gm)) for i in range(10,111)]
    def price(x):
        m=min((ur(b+v*W4**2/x**2),b,v)for b,v in sm)
        j=min((ur(b+v*W4**2/x**2),b,v)for b,v in sg)
        return r0+tau*m[0]+h*Q*j[0]/2,m,j
    v,m,j=price(r0)
    assert price(v)[0]<=v
    outer=Q*ur(F(1,3))
    size=(v+outer)**2
    B=F(load('density_tri_velocity/tight')['lower'])
    A=F(load('density_hidden_stein/speed')['noisy_actual_lag_lower']['A'])
    return dict(weight=choice,W4=up(W4),center=up(cen),motion=up(motion),explicit=up(explicit),pad=up(pad),
         test=up(r0),M_clip=up(m[1]),M_tail=up(m[2]),T_charge=up(tau*m[0]),G_clip=up(j[1]),
         G_tail=up(j[2]),gradient_charge=up(h*Q*j[0]/2),W2=up(v),A_outer=up(outer),A_upper=up(size),
         B_lower=str(B),A_lower=str(A),separated=B>F(up(size)))
if __name__=='__main__':
    out={i:main(i)for i in ('0','1')}
    print(json.dumps(out,indent=1))
    if (base/'lag.json').exists():assert out==load('density_odd_center/lag')
