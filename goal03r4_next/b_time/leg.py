"""Absolute first-moment costs for the nearest reverse leg on the old leg event."""
from pathlib import Path
import sys
from fractions import Fraction as F
import numpy as np
from mpmath import iv
iv.dps=53
R=iv.mpf
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'goal03r3/bridge'))
import leg_price as q
def constants():
    h=R('.001')
    s=iv.sqrt(2*h)
    mx=[]
    for j in range(7):
        t=iv.sqrt(3+iv.sqrt(9+8*j))
        mx.append(t**j*iv.exp(R(3)/4*(t*t/2-t**4/24)))
    c=q.u.b.c
    assert np.linalg.norm(c)/12**.5<.277
    a,u,v=R('.277'),R('47'),iv.sqrt(42)/6
    def coeff(X,B,J):
        return 6*(R('.8')*s*mx[0]+h*X),6*a*(R('.001415')*mx[0]+R('.8')*s*h*B+h*h*J/2)
    outer=coeff(u*mx[1]+v*mx[3],46*mx[1]+v*mx[3],(u*u+46**2)*mx[2]+92*v*mx[4]+v*v*mx[6])
    assert outer[0]<R('3.31') and outer[1]<R('.13')
    # In the 42 visible real coordinates at q=K+2, |Uz| <= 6.82 |sqrt(q)z|.
    assert R('.975')*R('47.67')/iv.sqrt(R(47))<R('6.82')
    assert R('6.82')*iv.sqrt(R(132))<R(79)
    # For t<=4 max(79,2t+v t^3) <=79. Above 4, t W^.75, t^3 W^.75 decrease.
    assert 8+v*64<79
    inner=coeff(79*mx[0],79*mx[0]+v*mx[3],2*79**2*mx[0]+158*v*mx[3]+v*v*mx[6])
    print('outer and inner A,D',*[float(x.b) for x in outer+inner])
    assert inner[0]<R('2.13') and inner[1]<R('.08')
    # True passive auxiliary for the earlier endpoint after one exact change of measure.
    good=4*(R('.8')*iv.exp(-R(81)/2)/9+iv.exp(-R('.368')*160)*(1-R('.736'))**(-21)/R('.368')/160)
    print('good-centre upper for discarded clipping',good.b)
    assert good<R('1e-14')
def cost():
    p=q.p
    r=q.r
    assert p.L==16 and p.N==r.N==4194304
    anchors=[]
    for i,rank in enumerate(r.ranks):
        z=p.certify(r.N,int(rank))
        for j,x in enumerate(r.radii):anchors.append((i,j,p.qfun(z+F(float(x)))[1],z))
    top=np.load(q.base/'leg.npz')['top']
    assert top.shape==(5,2,3,49)
    def integrate(i,level,power=1):
        return q.integrate(level,top[:,0,i],top[:,1,i],power,anchors)
    def term(t):
        return F('2.13')*integrate(2,F(t,213))+F('.08')*integrate(0,F(400-t,8))
    tail,k=min((term(k),k) for k in range(210,399,2))
    print('partition hundredths A, abs tail',k,float(tail))
    a=integrate(2,F(0),4)
    d=integrate(0,F(0),4)
    def rr(x):return R(x.numerator)/x.denominator
    p0=iv.exp(-R('.34')*132)*(1-R('.68'))**(-21)
    bad=p0**R('.75')*(R('3.31')*rr(a)**R('.25')+R('.13')*rr(d)**R('.25'))
    print('old single slot fourth, field, excluded, total',*map(float,(a,d,p0.b,bad.b,(bad+rr(tail)+R('1e-14')).b)))
    assert bad+rr(tail)+R('1e-14')<R('5.273331e-6')
    print('upper',(bad+rr(tail)+R('1e-14')).b)
if __name__=='__main__':
    constants()
    cost()
