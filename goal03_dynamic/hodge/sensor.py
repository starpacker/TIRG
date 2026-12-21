"""Simultaneous visible and full current functional with hidden feedback.
No parameter selection at replay. All projections are on the original Fourier ball."""
from fractions import Fraction as F
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.edge2 import check as edge
from mpmath import iv
from flow import make,charge,K,fmt
iv.dps=40
R=iv.mpf
s=iv.sqrt

def feedback(C):
    L=5400
    M=375
    T=R('.012')
    a=R('.1')
    b=R('.51')
    c=R('.39')
    r=R('.184')
    u=1476/R('.453')
    ut=1476*s(u*L)*iv.exp(R('.012')*(u-L))/(R('.453')*L-1476)
    at=M*iv.exp(R('51.964')-R('.2')*M)
    d=iv.exp(T*(R('.008')*M/R('.9514')-1))
    V4,V6=4250,31600000
    B=s(C)*(s(L)/2+R('.36')*s(M))
    E=s(C)/2*s(s(L*ut*V4))+R('.36')*s(11)*s(s(M*at*V4))
    W=s(C)/2*s(s(123))*s(s(L)*V4+(s(L)*ut)**(R(1)/3)*R(V6)**(R(2)/3))
    W+=R('1.62')*s(11)*s(V4)
    J=s(C)/6*s(123)*s(V6)
    n=1024
    cost=ph=pv=0
    for i in range(n):
        x=R(i+1)/n
        h=T*d*(a*x+b*x*x/2+c*x**4/4)
        x=R(i)/n
        y=a+b*x+c*x**3
        assert 0<=y<=1
        z=E*h+2*W*h*h+4*J*h**3
        l=1+B*h/s(r)
        m=(1-y)**2+(B*h)**2+B*h*s(r)
        t=s(R('1.26')*(r*l+m)/(1+r))
        ph+=m*(1+z/t)
        pv+=l*(1+z/t)
        cost+=z*(t+z)
    def high(x):
        den=10**12
        z=int(float(x.b)*den)+2
        assert R(z)/den>=x
        return F(z,den)
    return tuple(map(high,(R('.004')+ph*T/n,R('.004')+pv*T/n,cost*T/n)))

def upper(C):
    p,q,t=feedback(R(C))
    lam=F('2.36')*p
    assert p<q and p+(q-p)/3<lam
    def coeff(k):
        m={9:F(1,3),18:F(1,6),45:F(1,12)}.get(k,0)
        return lam**2/(4*(lam-p-(q-p)*m))
    rows,_,d0=make([coeff(k) for k in K])
    x,by=charge(rows)
    y=sum(F(u[0]) for u in by.values())
    return dict(geometry=C,hidden=fmt(p,-1),visible=fmt(q,-1),independent=fmt(t,-1),
                multiplier=fmt(lam,-1),gamma=fmt(d0,-1),first_upper=fmt(x[1],-1),other=by,
                KL_upper=fmt(t+d0+x[1]+y,-1))

def main():
    assert __debug__
    v=F('1.260486')
    assert F(json.loads((here/'flow.json').read_bytes())['mu_U_squared_upper'])<v
    edge.H.update({2:v,4:F(2010),6:F(11110000)})
    edge.H4=F(4250)
    b=edge.run()
    assert F(b['flow'][1]['radial'])<31600000
    return dict(A=upper('4.152'),B=upper('3.898'),edge=b)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
