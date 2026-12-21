"""Independent algebraic checks for the two horizons and input shell weights."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import runpy,json
here=Path(__file__).resolve().parent
def load(x):return json.loads((here.parent/x).with_suffix('.json').read_bytes())
v=runpy.run_path(str(here.parent/'strong_control_review/verify.py'))
K=v['K']
V,tau,o=[v[k] for k in ('cap','tau','obs')]
eta=F(load('vis_flow/limits')['visible']['upper'])
P=load('controlled_tilt/rate')
checked=load('controlled_tilt/checked')
st=load('controlled_tilt/static')['certificate']
sc=load('controlled_tilt/combined')['certificate']
R,W=map(F,(v['static'](r) for r in (st,sc)))
up=v['up']
assert __debug__

def long(key,relative):
    d=checked[key]
    y,b=map(F,d['relative_control' if relative else 'absolute_control'])
    l=F(62);c=b/y
    # Energy completion for w=y alpha-lambda d:
    # A0 alpha²+2(A1 alpha+b G)d-A2 d²
    A0=c*y*y-2*b*y
    A1=l*b
    L=F()
    for k in set(K):
        p=1+F('.66871')*k
        f=F(2,K.count(k)) if k in [9,18,45] else F()
        w=F(st['weights'][str(k)])
        assert w+2==F(sc['weights'][str(k)])
        t=w*(2*p+l)/(1-f)+2*p
        assert t>0
        A2=c*l*(l+2*p)
        assert (1-f)*(A0+A1*(A1+b*t)/A2)==b*y*w
        L=max(L,b*(b+A1/t)/A2)
    A,B,C=map(F,P[key]['weighted']['rates'])
    U=F(P[key]['visible']['upper'])
    M=F(P[key]['sensor']['upper'])
    g=y/63
    h=B*g*g+C*g**3
    rem=c*(A*g+h)**2+2*b*up(o,2)*h+L*(M*U)**2
    if relative:
        gain=-b*y*R-rem-((2*b-1)*tau**2+(b-1)**2*V)/(c-1)
        assert gain>=F(d['gap_lower'])>0
        assert gain/V>=F(d['fraction_lower'])
    else:
        assert c==2*b>1 and y==F(1,2)
        j=(1+(b-1)**2/(c-1))/2
        assert 0<j<=b*y
        gain=rem+j*W+(b*y-j)*R
        assert gain<=F(d['rate_upper'])
    return v['fmt'](gain)

def short(key):
    d=checked[key]
    lo,lin,quad=d['five_control']
    A,B,C=map(F,P[key]['hidden']['rates'])
    h=F('.016')/128
    mul=v['mul']
    u=tot=F()
    for i in range(128):
        z=F(2*i+1,256)
        y=(lo+lin*z+quad*z*z)/1000
        assert u<=y<=1
        # Expand the affine majorant in ordinary powers of local time.
        a=[u,(y-u)*h]
        b=mul(a,a);c=mul(a,b)
        q=[0]*4
        for price,x in [(A,a),(B,b),(C,c)]:
            for j,t in enumerate(x):q[j]+=price*t
        coeff=mul([q[0]+2*up(eta,2)]+q[1:],q)
        raw=h*(v['main'](y,F('.1465'))+sum(x/(j+1) for j,x in enumerate(coeff)))
        tot+=v['cut'](raw)
        u=v['cut'](u+(y-u)*h*(1-h/2+h*h/6))
    assert tot<=F(d['five_upper'])
    return v['fmt'](tot)

if __name__=='__main__':
    print(json.dumps({k:dict(gap=long(k,True),absolute=long(k,False),five=short(k)) for k in 'AB'},indent=1))
