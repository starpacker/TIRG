"""Parametric upper bound I(T)/T - (1-rho) V and five-frame controls."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'controlled_tilt'))
import result as z
assert __debug__ and z.here==here.parent/'controlled_tilt'
get=z.ref.get
V,o,R=z.V,z.o,z.R
tau=F(get('local_residual/paired')['norm_upper'])
W={F():R,F('.15'):F(get('paired_caps/ratio')['certificate']['upper']),
   F('1.4'):F(get('paired_caps/combined')['certificate']['upper']),F(2):z.W}
root,text=z.root,z.text
def verify():
    assert 0<tau<z.tau
    for d,key in [(F('.15'),'ratio'),(F('1.4'),'combined')]:
        v=get('paired_caps/'+key)
        assert F(v['lam'])==z.L and F(v['z'])==z.z
        assert all(F(v['certificate']['weights'][k])==F(x)+d for k,x in z.st['certificate']['weights'].items())
def price(key,y,b,rho):
    assert 0<=rho<=1 and b>y>0 and b>=F(1,2)
    c=b/y
    static=(b-1)**2/(c-1)+rho
    eig=(2*b-1)/(c-1)-rho
    terms=z.cap(key,y,b)[2]
    rest=terms['cross']+terms['response']+max(F(),eig)*tau**2
    for d,v in W.items():
        if static<=d*b*y and d:
            t=(static-w*b*y)/(d-w)
            assert 0<=t<=b*y
            return rest+(b*y-t)*prev+t*v
        w,prev=d,v
    return rest+b*y*prev+(static-w*b*y)*V
def ratio(key,y,b):
    l,r=0,10**16
    while l+1<r:
        m=(l+r)//2
        if price(key,y,b,F(m,10**16))<=0:l=m
        else:r=m
    assert l>0 and price(key,y,b,F(l,10**16))<=0
    return F(l,10**16)
choices={'A':('.6894','1.0479','.7051','1.0449',861,69,34),
         'B':('.6923','1.0483','.7077','1.0453',863,68,33)}
def visible():
    # Optimize the scalar subtraction in the projected residual price.
    cross=get('vis_flow/visible')['cross']
    def bound(i):
        g=F(i,10000)
        u=(2-12*g)*F(cross['1/12']['upper'])+(12*g-1)*F(cross['1/6']['upper'])
        assert F(1,12)<=g<=F(1,6)
        L=root(g*g*V+u)
        return o+max(F(),F(1,3)-2*g)*tau**2+2*tau*L
    i=min(range(834,1667),key=bound)
    return F(i,10000),bound(i)
def run():
    verify()
    g,eta=visible()
    assert eta<z.eta
    z.ref.prices=z.P
    z.ref.eta=eta
    z.ref.tau=tau
    out={}
    for key,v in choices.items():
        y,b,t,d=map(F,v[:4])
        gap=-price(key,y,b,F())
        rate=price(key,t,d,F(1))
        frac=ratio(key,t,d)
        old=get('controlled_tilt/checked')[key]
        short=z.ref.five(key,*v[4:])
        assert gap>F(old['gap_lower']) and rate<F(old['rate_upper'])
        assert frac>F(old['fraction_lower']) and F(short)<F(old['five_upper'])
        out[key]=dict(gap_control=v[:2],ratio_and_rate_control=v[2:4],
          gap_lower=text(gap,True),rate_upper=text(rate),fraction_lower=text(frac,True),
          five_upper=short,five_control=v[4:],visible_price=text(eta),g=str(g))
    return out
if __name__=='__main__':print(json.dumps(run(),indent=1))
