"""A camera. A smaller support by optimizing the orientation test before charging the clock."""
from fractions import Fraction as Q
from mpmath import iv
import json
from pathlib import Path
iv.dps=58
base=Path(__file__).resolve().parent.parent
R=iv.mpf
exp=iv.exp
def vr(x):
    y=Q(x)
    return R(y.numerator)/y.denominator
tau=Q('.30');L=Q('1.37');u=(tau+L)/2
d=R('3.0061');w=R('1.03901');d0=R('3.266')
lam=1/(exp(vr(L))-1)
A=1+lam
def sech(x):return 2/(exp(x)+exp(-x))
def tanh(x):return (exp(2*x)-1)/(exp(2*x)+1)
T=R('1.74')
v=lam/sech(T)
V=(1+2*lam)/(iv.sqrt(1+2*lam+v*v)+v)
def piece(z):
    t=vr(z);r=tanh(t)
    if z<=tau:return A*(1-sech(t))
    if z<=u:return A*(1-exp(vr(tau))*(1-r)*(1+t-vr(tau)))
    return A*(1-((1+r)*exp(-vr(L))+(1-r)*exp(vr(tau))*(1+vr(L-tau)))/2)
def margin(z,excess):
    x=vr(z)
    K=2*x*tanh(x)
    y=d*piece(z)-K
    if excess:y+=w*(K-d0*(1-V*sech(x)))
    return y
def segment(low,high,excess):
    # Secant lower bound, |margin''| <= 32 on each interval.
    stack=[(low,high)]
    cells=0;floor=R(100).a;smallest=high-low
    while stack:
        a,b=stack.pop()
        lo=min(margin(a,excess).a,margin(b,excess).a)
        price=4*vr((b-a)**2)
        if lo>price:
            cells+=1
            floor=min(floor,(lo-price).a)
            smallest=min(smallest,b-a)
        else:
            assert b-a>Q(1,10**8),(a,b,lo)
            m=(a+b)/2
            stack.extend(((a,m),(m,b)))
    print('s interval',str(low),str(high),'cells',cells,'min lower margin',float(floor),'shortest width',float(smallest))
def js(z):
    # For s>=T, derivative of 1-V sech(s)-A phi(tanh s)
    # is sech(s)^2 (V sinh(s) - A s). The sign changes exactly once.
    lo=R('2.26');hi=R('2.27')
    def derivative(x):return V*(exp(x)-exp(-x))/2-A*x
    assert derivative(lo)<0<derivative(hi) and T<lo
    h=1-V*sech(lo)-A*(hi*tanh(hi)+iv.log(sech(hi)))
    assert h>R('.015')
    # On [tanh(z),tanh(T)] use concavity, with the left endpoint
    # following from phi <= 1-sech(s).  The right endpoint is covered above.
    print('JS large s minimum gap lower',float(h.a))
def check():
    assert __debug__
    z=iv.log((lam+V*exp(T))/A)
    assert z>vr(u) and z<T
    js(z)
    assert A*exp(vr(tau))<2
    assert d*vr('3.535')*2+4+2*vr(u)<32
    assert d*vr('2.07')+4+2*vr('1.2')<32
    assert d*vr('2.07')+(w-1)*(4+12)+w*d0<32
    assert 2*vr(tau)/(A*tanh(vr(tau)/2))<d
    segment(tau,u,False)
    segment(u,Q('1.2'),False)
    segment(Q('1.2'),Q(6),True)
    assert d*piece(Q(6))+(w-1)*12*tanh(R(6))>w*d0
    print('z coverage',float(z.a),'unclipped leg log cap',float(u-tau))
    # Upper-rounded inputs from first_bounds.py and the independently checked clock.
    D=R('.000775002302942')
    S=R('.0000004840617392')
    tail=R('.00007526458')
    receipt=json.loads((base/'first_bounds.json').read_text('utf8'),parse_float=str)
    clock=json.loads((base/'joint_fiber'/'price.json').read_text('utf8'))
    assert Q(clock['S_upper'])<=Q('.0000004840617392')
    assert Q(receipt['Dv_upper'])<=Q('.000775002302942')
    old=json.loads((base.parent/'goal03r3'/'CERTIFICATE.json').read_text('utf8'),parse_float=str)
    assert Q(old['certified_inputs']['A_log_tail_upper'])<=Q('.00007526458')
    cost=2*A*vr(u-tau)*S
    value=d*(D+cost)+w*tail
    print('D_star, clock upper, tail upper, total upper',D,cost.b,(w*tail).b,value.b)
    assert value<R('.002410022501652') and D/A<R('.000578068824095')
    print('mixed JS upper', (D/A).b)
if __name__=='__main__':check()
