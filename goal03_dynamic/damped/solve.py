"""Check simultaneous relative and absolute contractions, and a short-record price."""
from math import ceil,isqrt
from fractions import Fraction as F
from pathlib import Path
import json
assert __debug__
here=Path(__file__).resolve().parent
def get(k):return json.loads((here.parent/(k+'.json')).read_bytes())
def text(x,lower=False):
    assert x>=0
    n=(x*10**17//1 if lower else ceil(x*10**17))
    return f'{n//10**17}.{n%10**17:017d}'
def root(x):return F(isqrt(x*10**50//1)+1,10**25)
def up(x):return F(ceil(x*10**25),10**25)
tau=F(get('force_cv/checked')['norm_upper'])
V=F(get('channel/rescale')['full']['upper'])
o=F(get('vis_flow/visible')['visible']['upper'])
eta=F(get('vis_flow/limits')['visible']['upper'])
prices=get('damped/prices')
st=get('damped/static')
mix=get('damped/combined')['certificate']
lam,z=F(st['lam']),F(st['z'])
R=F(st['certificate']['upper'])
for k,w in st['certificate']['weights'].items():
    p=1+F('.66871')*int(k)
    t=lam/(z*(2*p+lam)-1)
    f={9:F(1,3),18:F(1,6),45:F(1,12)}.get(int(k),0)
    assert t>0 and F(w)==(1-f)*(t-2*p)/(2*p+lam)
    assert (1/t+1/lam)/(2*p+lam)==z/lam
    assert F(mix['weights'][k])==F(w)+2
def base(key):
    x=prices[key]
    m,u=F(x['sensor']['upper']),F(x['visible']['upper'])
    return (m*u)**2*z/lam
def cap(key,y,b,kind='weighted'):
    assert lam==82
    a,d,e=map(F,prices[key][kind]['rates'])
    assert 0<y<b and b>=F(1,2)
    c=b/y
    g=y/(1+lam)
    r=(d+e*g)*g*g
    n=a*g+r
    score=(2*b-1)/(c-1)
    static=(b-1)**2/(c-1)*V
    impact=2*b*root(o)*r+c*n*n
    delta=static+b*y*(R+base(key))+impact
    return delta+score*tau*tau,V+delta+max(F(),score-1)*tau*tau
def long(key):
    y=F('.366' if key=='A' else '.370')
    b=F('1.037')
    baseline=cap(key,y,F(1))[0]
    rel=cap(key,y,b)[0]
    ub=cap(key,F(1,2),F(1))[1]-V-R/2+F(mix['upper'])/2
    assert rel<baseline<0 and ub<V
    return dict(y=str(y),b=str(b),linear_cost=text(base(key)),unshifted_gap=text(-baseline,True),
                actual_gap=text(-rel,True),loss_fraction=text(-rel/V,True),absolute_cap=text(ub))
def five(key,lo,lin,quad):
    r=F('.1465')
    cross=get('vis_flow/visible')['cross']
    w=(2-12*r)*F(cross['1/12']['upper'])+(12*r-1)*F(cross['1/6']['upper'])
    assert F(1,12)<=r<=F(1,6)
    root_cross=root(V*r*r+w)
    def center(y):
        aa=2*y*(1-r)-1
        bb=2*y*root_cross
        v=tau if aa>=0 else min(tau,-bb/(2*aa))
        return V*(1-y)**2+y*(2-y)*o+v*(aa*v+bb)
    ngrid=128
    h=F('.016')/ngrid
    g=total=F()
    a,d,e=map(F,prices[key]['hidden']['rates'])
    for j in range(ngrid):
        x=F(2*j+1,2*ngrid)
        y=(lo+lin*x+quad*x*x)/1000
        assert g<=y<=1
        w=g+(y-g)*h
        coef=[F(),a,d,e]
        def mean(j):return sum(g**k*w**(j-k) for k in range(j+1))/(j+1)
        vals=[mean(k) for k in range(7)]
        cst=2*root(eta)*sum(b*vals[i] for i,b in enumerate(coef))
        cst+=sum(b*c*vals[i+j] for i,b in enumerate(coef) for j,c in enumerate(coef))
        total+=up(h*(center(y)+cst))
        g=up(g+(y-g)*(h-h*h/2+h**3/6))
    assert total<F(get('strong_control/checked')['five'][key]['upper'])
    return text(total)
def run():
    return {k:dict(long=long(k),short_upper=five(k,*v)) for k,v in
            {'A':(766,84,64),'B':(768,83,62)}.items()}
if __name__=='__main__':print(json.dumps(run(),indent=2))
