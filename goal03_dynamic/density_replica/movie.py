"""Use only audited moments and static losses. All final bounds round outward."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json,sys
base=Path(__file__).resolve().parent
def read(name):return json.loads((base.parent/('density_'+name+'.json')).read_bytes())
D=10**23
def rt(x):
    n=isqrt(x.numerator*D*D//x.denominator)
    return F(n+(n*n*x.denominator<x.numerator*D*D),D)
def up(x):
    y=-(-x.numerator*D//x.denominator)
    assert y>=0
    return '%d.%023d'%(y//D,y%D)
def terms(arm,moments=None):
    orig=read('hist_poisson/checked')[arm]
    n=read('hist_hs/moments')[arm]
    v=read('hist_static/visible')[arm]
    d=read('replica/loss')[arm]
    div=F(read('stationary_lsi/cubic')['estimates']['kl'])
    def moment(t):
        m=n[t]
        return F(m['second'])+F('.425192')*rt(F(m['fourth'])-F(m['second_lower'])**2)
    I={'plus':(rt(moment('minus'))+F('.1472')/F(1732,1000))**2/250,'minus':moment('plus')/250}
    out={}
    for t in ['plus','minus']:
        g=F(orig[t]['actual_fourth']) if moments is None else F(moments[t])
        charge=(F(v[t]['lower'])**2/F(v['norm']['upper']))**2
        assert F(v[t]['lower'])>0
        loss=F(d[t]['mmse_before_information'])
        s=F(d[t]['lambda_loss'])
        a=g-loss+s*div-charge
        b=s*I[t]
        assert a>0
        out[t]=dict(moment=up(g),mutual=up(I[t]),lambda_loss=int(s),charge_lower=str(charge),
                    intercept=up(a),slope=up(b),variance=up(a+b/3))
    return out
def price(arm,a,b,delta=None):
    s=read('static_lift/checked')[arm]
    v=read('fisher_p/checked')['norm']
    tail=read('steady_tail/checked')
    if delta is None:delta=2*F(v['P4'])+F(v['Q4'])
    S,J,C,G=map(F,(s[k]for k in ('nonJ_rms','Jv','J2_lower','gradient_charge')))
    Z=F(v['Z'])
    x=rt(rt(a)/125)*(rt(rt(b))+delta)
    def value(j):
        z=rt(Z*Z*F(j+1,1024))
        d=rt(Z*Z*F(1024-j,1024))
        w=S+z/2
        now=min(2*J-C+G+w*w,(w/2+rt(J+w*w/4))**2)
        h=x*x/2+4*x*d/3+d*d
        return now+h,j,h,now,x,d
    (cost,j,h,now,x,d)=max(map(value,range(1024)))
    prices={t:up(F('.016')*(F(r['JS'])*cost+F(r['tail_rate'])))for t,r in tail.items()if t.startswith('.')}
    return dict(variance=[up(a),up(b)],delta=up(delta),x=up(x),d=up(d),cell=j,
                now=up(now),history=up(h),rate=up(cost),cuts=prices,upper=min(prices.values()))
def main():
    tab={}
    for c in 'AB':
        z=terms(c)
        tab[c]=dict(matrix=z,price=price(c,*[F(z[t]['variance'])for t in ['plus','minus']]))
    return tab
if __name__=='__main__':
    tab=main()
    for k in 'AB':print(k,tab[k]['price'])
    p=base/'movie.json'
    if '--save'in sys.argv:p.open('xb').write((json.dumps(tab,indent=1)+'\n').encode())
    else:assert tab==json.loads(p.read_bytes())
