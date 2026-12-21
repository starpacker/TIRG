"""History projection from the continuous observation innovations. Rational upper."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt,ceil
import json,sys
home=Path(__file__).resolve().parent
def load(p):return json.loads((home.parent/(p+'.json')).read_bytes())
def root(x):
    q=10**26
    a=isqrt(x.numerator*q*q//x.denominator)
    return F(a+(a*a<x*q*q),q)
def out(x):
    q=10**23; y=ceil(x*q)
    return f'{y//q}.{y%q:023d}'
def all_inputs(c):
    t=load('density_prefix/tail')
    z=load('density_hist_cov/center')
    S=load('density_visible_sector/checked')[c]
    P,N=map(F,load('density_history_schmidt/checked')[c]['norm4sq'])
    return dict(T=F(t['T']),B2=F(t['tau2'])/3,x2=F(z['rms']),x4=F(z['L4']),S=root(F(S['projected_U'])),P=P,N=N)
def calc(T,B2,x2,x4,S,P,N,R=9,I=2048,J=512,D=14):
    # a: root of the time-averaged quadratic variation price, before residual.
    # d^2 bounds the available energy of the rough unpredicted drift.
    a=root(T*P/4)*(root(N)+x4)
    c=F(4,3)*root(F(2))
    ell2=P*P/(D*R**2)
    # Upper on an arbitrary u in [i/I, (i+1)/I] where u=||U_R||4/sqrt(P).
    # Fixed point represents nonnegative bounds, all products in integers.
    scale=10**17; C=ceil(c*scale)
    candidates=[]
    for i in range(I):
        f=ceil(scale*a*(i+1)/I)
        w=ceil(scale*root(ell2*(1-F(i,I)**4)))
        y=scale*(f*f+w*w)+C*f*w
        v=2*scale*f+C*w
        candidates.append((y,v))
    def hist(d2):
        d=root(d2)
        z=ceil(scale*R*root(T*d2/4))
        price,i=max((y+v*z,i)for i,(y,v) in enumerate(candidates))
        plus=F(price+scale*z*z,scale**3)
        minus=a*a+c*a*d+d2
        return (plus+minus)/2,plus,minus,i
    # z=||E[OZ | Y]||_2. Use z^2 intervals throughout.
    def current(z2):return (S+(root(z2)+x2)/2)**2
    h,p,m,i=hist(B2)
    def price(j):
        h,p,m,i=hist(B2*F(J-j,J))
        w=current(B2*F(j+1,J))
        return h+w,j,p,m,i,w
    rate,j,p0,m0,i0,s=max(price(j)for j in range(J))
    return dict(R=R,I=I,J=J,B=out(root(B2)),regular=out(a),history=out(h),positive=out(p),negative=out(m),
        visible_now=out(current(B2)),four_JS_rate=out(rate),worst_cell=j,cap_cell=i0,history_cap_cell=i,
        joint_positive=out(p0),joint_negative=out(m0),joint_current=out(s))
def report():
    cuts=load('density_prefix_cut/checked')
    ans={}
    for k in 'AB':
        x=all_inputs(k)
        y=calc(**x)
        v=F(y['four_JS_rate'])
        total,z=min((x['T']*(v/(1-F(z))+F(u)),z)for z,u in cuts['rates'].items())
        ans[k]=dict(**y,cut=z,KL=out(total))
    return ans
if __name__=='__main__':
    z=report();print(json.dumps(z,indent=1))
    f=home/'checked.json'
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as w:json.dump(z,w,indent=2);w.write('\n')
    else:assert z==json.loads(f.read_bytes())
