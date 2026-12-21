"""Account for all Hermite ranks of T_h and for the marked sector already closed."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_peak'))
from account import *
from math import isqrt
def sqrt(x):
    assert x>=0
    return F(1+isqrt(x.numerator*10**52//x.denominator),10**26)
def prices(updated):
    tail=read('density_budget/tail')
    G=read('density_cycle/lower'if updated else'density_budget/low')
    new6=read('density_cycle/down')['six'] if updated else read('density_eight_six/checked')['projection']
    new7=read('density_cycle/checked')['residual'] if updated else read('density_oct/back7')['price']
    new8=read('density_cycle8/cycle678')['price'] if updated else read('density_oct/action3')['steps'][-1]['last']
    inc=G['raising']
    x=F(G['increment_residual'])
    a=F(inc['(4, 6)'])+F(inc['(5, 6)'])+F(new6['negative'])+F(read('density_second/checked')['residual']['negative'])
    b=F(inc['(5, 7)'])+F(new7['negative'])+F(read('density_pair7/checked')['residual_negative'])+F(read('density_second/rise')['negative'])
    c=F(new8['negative'])
    d=F((read('density_cycle/rise9')if updated else tail['7_9'])['negative'])+F(tail['8_9']['negative'])
    e=F(tail['8_10']['negative'])
    z=read('density_compensate/energy')
    J=F(read('density_small_k/checked')['10']['budget'])
    E=F(z['energy'])
    P=read('density_reprice/checked')
    sig=F(P['H'])+F(P['negative'])+F(P['inverse'])
    fee=sqrt(J*sig)+F(P['amplitude_error'])
    start=F(G['combined_center'][0])-fee-F(P['history'])
    r=x*x+a*a+b*b+c*c
    price=sqrt(E*r)
    full=sqrt(E*(r+d*d+e*e))
    oldcenter=read('density_lowplan/checked')['center']
    assert F(G['combined_center'][0])<=F(oldcenter[0])+F(G['increment_center'][0])+F(1,10**22)
    return dict(negative=[hi(q)for q in (x,a,b,c,d,e)],center=G['combined_center'],old_spectral_error=hi(fee),
                fee_to_eight=hi(price),fee_to_ten=hi(full),
                correction_interval=[lo(F(G['combined_center'][0])-full-fee),hi(F(G['combined_center'][1])+full+fee)],
                less_9_and_10={k:lo(v+start-price)for k,v in baseline().items()},
                all_static_with_marked_sector={k:lo(v+start-full)for k,v in baseline().items()})
if __name__=='__main__':
    print(json.dumps(dict(unit='1e-6',after_octet=prices(False),after_returns=prices(True),
        unpriced='time-separated histories with fewer than five ordinary uniform slots',
        full_sign=None,confirmation=False,reopen=False,gate_D=False),indent=1))
